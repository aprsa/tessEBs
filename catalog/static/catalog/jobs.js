// The progress dialog of the TIC page.
//
// The buttons whose forms have a data-job-title (adding a TIC, refreshing its
// metadata, syndicating its data) start a job on the server, which answers at
// once; the dialog then polls the job and shows its steps, how far the current
// step is, and how it ended. A job keeps running when the dialog is hidden or
// the page is left, and the page shows it again when it is opened while the job
// is still running. The buttons whose forms have a data-loading (ephemerides,
// triage) open a page that takes a while to build; the dialog says so until it
// opens. Without JavaScript, the forms work as they always did.

(() => {
    const dialog = document.getElementById('job-dialog');
    if (!dialog) {
        return;
    }

    const POLL_INTERVAL = 1000;  // ms
    const title = dialog.querySelector('.job-title');
    const steps = dialog.querySelector('.job-steps');
    const bar = dialog.querySelector('.job-bar');
    const status = dialog.querySelector('.job-status');
    const notes = dialog.querySelector('.job-messages');
    const closeButton = dialog.querySelector('.job-close');

    let watching = null;  // the URL of the job the dialog shows, while it runs
    let reloadOnClose = false;  // the page shows what a finished job changed once it is reloaded

    const sleep = ms => new Promise(resolve => setTimeout(resolve, ms));

    function item(text, className) {
        const li = document.createElement('li');
        li.textContent = text;
        li.className = className;
        return li;
    }

    function open(text) {
        title.textContent = text;
        steps.replaceChildren();
        notes.replaceChildren();
        status.textContent = '';
        status.className = 'job-status';
        bar.hidden = false;
        bar.removeAttribute('value');  // indeterminate until the job counts something
        closeButton.textContent = 'Hide';
        reloadOnClose = false;
        if (!dialog.open) {
            dialog.showModal();
        }
    }

    function finish(note, className = '') {
        watching = null;
        bar.hidden = true;
        status.textContent = note;
        status.className = `job-status ${className}`;
        closeButton.textContent = 'Close';
        closeButton.focus();
    }

    function show(job) {
        const running = job.state === 'running';
        steps.replaceChildren(...job.steps.map((text, i) => {
            const last = i === job.steps.length - 1;
            const state = !last ? 'done' : running ? 'current' : job.state === 'done' ? 'done' : 'failed';
            return item(text, `job-step job-step-${state}`);
        }));
        notes.replaceChildren(...job.messages.map(([level, text]) => item(text, `message message-${level}`)));

        if (running) {
            if (job.items_total) {
                bar.max = job.items_total;
                bar.value = job.items_done ?? 0;
                status.textContent = `${job.items_done ?? 0} of ${job.items_total}`;
            } else {
                bar.removeAttribute('value');
                status.textContent = '';
            }
            status.className = 'job-status';
            return;
        }

        reloadOnClose = true;
        finish(job.state === 'done' ? 'Done; closing this dialog reloads the page.' : 'Stopped; closing this dialog reloads the page.');
    }

    // the JSON of a response; anything else means the session expired (the login page
    // came back instead) or the server failed (an error page):
    async function json(response) {
        const type = response.headers.get('Content-Type') || '';
        if (type.includes('application/json')) {
            return response.json();
        }
        if (response.ok) {
            const error = new Error('you are no longer logged in; please log in again');
            error.final = true;
            throw error;
        }
        throw new Error(`the server answered ${response.status} ${response.statusText}`);
    }

    async function watch(job) {
        watching = job.url;
        show(job);
        if (job.state !== 'running') {
            return;
        }
        let failures = 0;
        while (watching === job.url && dialog.open) {
            await sleep(POLL_INTERVAL * Math.min(1 + failures, 10));
            if (watching !== job.url || !dialog.open) {
                return;
            }
            try {
                const response = await fetch(job.url, {headers: {'Accept': 'application/json'}});
                const update = await json(response);
                if (!response.ok) {
                    throw Object.assign(new Error(update.error || response.statusText), {final: true});
                }
                failures = 0;
                show(update);
                if (update.state !== 'running') {
                    return;
                }
            } catch (error) {
                if (error.final) {
                    finish(`Cannot follow the job: ${error.message}.`, 'job-status-error');
                    return;
                }
                // the job runs on regardless, so a lost connection only delays the news:
                failures += 1;
                status.textContent = `Lost contact with the server (${error.message}); trying again…`;
                status.className = 'job-status job-status-warning';
            }
        }
    }

    // buttons that start a job:
    document.querySelectorAll('form[data-job-title]').forEach(form => {
        form.addEventListener('submit', async event => {
            event.preventDefault();
            open(form.dataset.jobTitle);
            status.textContent = 'Starting…';
            try {
                const response = await fetch(form.action, {
                    method: 'POST',
                    body: new FormData(form),
                    headers: {'Accept': 'application/json'},
                });
                const job = await json(response);
                if (!response.ok) {
                    throw new Error(job.error || response.statusText);
                }
                await watch(job);
            } catch (error) {
                notes.replaceChildren(item(`It could not be started: ${error.message}.`, 'message message-error'));
                finish('');
            }
        });
    });

    // buttons that open a page that takes a while to build:
    document.querySelectorAll('form[data-loading]').forEach(form => {
        form.addEventListener('submit', () => {
            open(form.dataset.loading);
            status.textContent = 'The server is building the page; it opens as soon as it is ready.';
        });
    });

    closeButton.addEventListener('click', () => dialog.close());
    dialog.addEventListener('close', () => {
        watching = null;
        if (reloadOnClose) {
            location.reload();
        }
    });

    // coming back to this page (say, with the Back button) from a page that a
    // data-loading button opened shows it as it was left, dialog and all:
    window.addEventListener('pageshow', event => {
        if (event.persisted && dialog.open && watching === null && !reloadOnClose) {
            dialog.close();
        }
    });

    // a job that is still running (started before the page was opened) is shown as well:
    const running = JSON.parse(document.getElementById('running-jobs')?.textContent || '[]');
    if (running.length > 0) {
        open(running[0].title);
        watch(running[0]);
    }
})();
