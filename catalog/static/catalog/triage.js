// The triage page: compares a signal of a TIC with the light curves of the stars around it, links
// the stars that show the signal too, and sets the one that it comes from.
//
// #triage-config has the state of the TIC and of the stars around it that are in the database
// (see triage.state), and the addresses of the APIs. What is done here is sent to the triage API,
// which answers with what changed and the new state, and the page is drawn again from that.

(() => {
    const config = JSON.parse(document.getElementById('triage-config').textContent);
    const {urls} = config;
    const token = document.querySelector('[name=csrfmiddlewaretoken]').value;
    const $ = id => document.getElementById(id);

    const MOST_COMPARED = 3;  // stars next to the TIC, which is as many as fit next to each other
    const MOST_LISTED = 200;

    let state = config.state;
    const target = state.stars[0].tess_id;
    const asked = new URLSearchParams(location.search);

    let chosen = null;  // the signal of the TIC that this is about: the primary key of its EB
    let compared = [];  // TESS IDs
    let neighbors = null;  // the stars around the TIC that MAST lists, once it has answered
    let depths = null;  // the eclipse depths by TESS ID, once they are measured
    let lightLost = {};  // the light that the stars lose in them, by TESS ID, if the provenance has it
    let signalDepth = null;  // the depth that the other stars have to explain, the provenance that it is from,
    let signalProvenance = null;
    let signalDilution = null;  // and which dilution of the stars goes with it
    let linedUp = null;  // the times that the depths are from, if the eclipses do not line up in all of those in view
    const jobs = new Map();  // what is being done to a star, by TESS ID
    const columns = new Map();  // the plots of the stars that are shown, by TESS ID


    // Small helpers

    const make = (tag, properties = {}, ...children) => {
        const element = Object.assign(document.createElement(tag), properties);
        element.append(...children);
        return element;
    };
    const address = (url, id, provenance = '') => url.replace('TESS_ID', id).replace('PROVENANCE', encodeURIComponent(provenance));
    const capitalized = text => text[0].toUpperCase() + text.slice(1);
    const percent = value => value == null ? '—' : `${(100 * value).toFixed(Math.abs(value) < 0.1 ? 1 : 0).replace(/^-0.0$/, '0.0')}%`;
    const day = date => new Date(`${date}T00:00`).toLocaleDateString('en-US', {year: 'numeric', month: 'short', day: 'numeric'});
    const sleep = ms => new Promise(resolve => setTimeout(resolve, ms));

    function link(text, url) {
        return make('a', {href: url, target: '_blank', textContent: text});
    }

    function textButton(text, onclick) {
        return make('button', {type: 'button', className: 'link-button', textContent: text, onclick});
    }

    // An icon with a tooltip, one of a group: a link if `action` is an address, or else a button,
    // which is off without an action:
    function tool(name, tip, action, busy = false) {
        const element = typeof action === 'string'
            ? make('a', {href: action, target: '_blank'})
            : make('button', {type: 'button', onclick: action, disabled: !action});
        element.dataset.tip = tip;
        element.setAttribute('aria-label', tip);
        if (busy) {
            element.append(make('span', {className: 'busy'}));
        } else {
            const [svg, use] = ['svg', 'use'].map(tag => document.createElementNS('http://www.w3.org/2000/svg', tag));
            use.setAttribute('href', `#icon-${name}`);
            svg.append(use);
            element.append(svg);
        }
        return element;
    }

    function select(element, options, value = element.value) {
        element.replaceChildren(...options);
        if ([...element.options].some(option => option.value === String(value))) {
            element.value = value;
        }
    }

    // Says something at the bottom of the window, until it says something else:
    function say(level, ...lines) {
        $('said').className = `message message-${level} said`;
        $('said').replaceChildren(textButton('Close', () => { $('said').hidden = true; }), ...lines.map(line => make('div', {textContent: line})));
        $('said').hidden = false;
    }

    // The JSON that an API answers with; anything else means that the session expired (the login page
    // came back instead) or that the server failed (an error page):
    async function ask(url, data = null) {
        const headers = {'Accept': 'application/json'};
        const response = await fetch(url, data === null ? {headers} : {
            method: 'POST',
            headers: {...headers, 'X-CSRFToken': token},
            body: new URLSearchParams(data),
        });
        if (!(response.headers.get('Content-Type') || '').includes('application/json')) {
            throw new Error(response.ok ? 'You are no longer logged in; please log in again.' : `The server answered ${response.status} ${response.statusText}.`);
        }
        const answer = await response.json();
        if (!response.ok) {
            throw new Error(answer.error);
        }
        return answer;
    }


    // The state: stars, signals and ephemerides

    const star = id => state.stars.find(({tess_id}) => tess_id === id);
    const signal = () => star(target).signals.find(({eb}) => eb === chosen);
    const shown = () => [target, ...compared];
    const has = (id, provenance) => star(id).provenances.includes(provenance);
    const provenance = () => $('provenance').value;
    const ephemeris = () => state.stars.flatMap(({ephemerides}) => ephemerides).find(({id}) => String(id) === $('ephemeris').value);
    const linked = () => signal()?.group ? state.stars.flatMap(({tess_id, signals}) => signals.filter(({group}) => group === signal().group).map(found => ({tess_id, ...found}))) : [];
    const isLinked = id => linked().some(({tess_id}) => tess_id === id);

    // The signal of a star that is the same as the chosen one: a linked one, or else the one with
    // the period of the selected ephemeris:
    function counterpart(id) {
        if (id === target) {
            return signal();
        }
        return linked().find(({tess_id}) => tess_id === id) ?? star(id)?.signals.find(({eb}) => ephemeris()?.same_period.includes(eb));
    }

    const hasSameEpoch = ({eb}) => ephemeris().same_epoch.includes(eb);

    // The least depth on a star that gives the depth seen on the TIC:
    function depthNeeded({dilution}) {
        return signalDepth !== null && dilution !== null ? signalDepth * dilution[signalDilution] : null;
    }


    // The signals of the TIC

    function drawSignals() {
        const {signals} = star(target);
        $('no-signals').hidden = signals.length > 0;
        $('signals').hidden = signals.length === 0;
        $('signals').tBodies[0].replaceChildren(...signals.map(found => {
            const others = state.stars.slice(1).flatMap(({tess_id, signals}) => signals.filter(({group}) => group && group === found.group).map(other => ({tess_id, ...other})));
            const used = star(target).ephemerides.find(({id}) => id === found.ephemeris);
            const cells = [
                signals.length === 1 ? found.signal : make('label', {}, make('input', {
                    type: 'radio', name: 'signal', checked: found.eb === chosen, onchange: () => choose(found.eb),
                }), found.signal),
                used?.text ?? 'none',
                make('span', {}, capitalized(found.label), found.origin ? ' (origin)' : '', found.release_date ? ` (withheld until ${day(found.release_date)})` : '', ' ',
                    ...(found.settled && !found.origin ? [] : [textButton('change', () => askDisposition(found))])),
                others.length ? make('span', {}, ...others.flatMap(({tess_id, origin}, i) => [
                    i ? ', ' : '', link(tess_id, address(urls.page, tess_id)), origin ? ' (origin)' : '',
                ])) : '—',
                found.contributed_by.join(', ') || '—',
            ];
            return make('tr', {className: signals.length > 1 && found.eb === chosen ? 'picked' : ''}, ...cells.map(cell => make('td', {}, cell)));
        }));
    }

    // Chooses the signal that the page is about, and phases with its ephemeris:
    function choose(eb) {
        chosen = eb;
        choices(signal()?.ephemeris);
        redraw();
    }


    // The stars around the TIC

    // The buttons of a star: its metadata, its data and its pages:
    function tools(id) {
        const known = star(id), job = jobs.get(id);
        const start = (...kinds) => job ? null : () => run(id, kinds);
        return [
            known ? tool('refresh', 'Refresh metadata', start('add'), job?.kind === 'add') : tool('add', 'Add to the database', start('add'), job?.kind === 'add'),
            tool('syndicate', known ? 'Syndicate data' : 'Add and syndicate data', start(...(known ? [] : ['add']), 'syndicate'), job?.kind === 'syndicate'),
            tool('ephemerides', known?.provenances.length ? 'Ephemerides' : 'Ephemerides: syndicate data first', known?.provenances.length ? address(urls.ephemerides, id) : null),
        ];
    }

    // What the database has of a star, or what is being done to get it there:
    function databaseText(id) {
        const known = star(id);
        return jobs.get(id)?.text ?? (!known ? 'no' : known.provenances.join(', ') || 'metadata only');
    }

    function signalsCell(id) {
        const known = star(id), same = counterpart(id);
        if (!known) {
            return ['—'];
        }
        const texts = known.signals.map(found => {
            const isSimilar = id !== target && found === same && !isLinked(id);
            return `${found.signal}, ${found.label}` + (found.origin ? ' (origin)' : '') + (!isSimilar ? '' : hasSameEpoch(found) ? ': same period and epoch' : ': same period');
        });
        const buttons = [];
        if (isLinked(id) && same && !same.origin) {
            buttons.push(textButton('unlink', () => change({action: 'unlink', eb: same.eb})));
        } else if (id !== target && !isLinked(id) && signal() && ephemeris()) {
            buttons.push(textButton('link', () => change({action: 'link', eb: chosen, star: id, ephemeris: ephemeris().id})));
        }
        return [`${texts.join('; ') || 'none'} `, ...buttons];
    }

    function drawNeighborhood() {
        const known = state.stars.slice(1), others = (neighbors ?? []).filter(({tess_id}) => !star(tess_id));
        const radius = Number($('radius').value);
        const within = [...known, ...others].filter(({tess_id, separation}) => separation !== null && separation <= radius || isLinked(tess_id));
        within.sort((a, b) => (a.separation ?? Infinity) - (b.separation ?? Infinity));
        const isAble = row => depthNeeded(row) === null || depthNeeded(row) <= 1;
        // what can be said without the depths is listed at once; the rest once they are measured:
        const listed = within.filter(row => star(row.tess_id)?.signals.length || compared.includes(row.tess_id) || jobs.has(row.tess_id)
            || depths !== null && ($('faint').checked || isAble(row))).slice(0, MOST_LISTED);
        const rows = [star(target), ...listed];
        const most = Math.max(...rows.map(({tess_id}) => lightLost[tess_id] ?? 0));

        $('signal-depth').textContent = `${signalDepth === null ? 'depth' : percent(signalDepth)} seen on the target`
            + (signalDepth === null || signalProvenance === provenance() ? '' : ` in ${signalProvenance}, which shows the eclipses more clearly than ${provenance()}`);
        const able = within.filter(isAble).length;
        $('summary').textContent = [
            neighbors === null ? `asking MAST for the stars within ${radius}″…`
                : signalDepth !== null ? `${able} of the ${within.length} stars within ${radius}″ are bright enough to cause this signal`
                    : `${within.length} stars within ${radius}″` + (depths === null ? '' : '; how deep the eclipses are is not known, so none are left out'),
            ...(compared.length ? [`comparing with ${compared.join(', ')}`] : []),
        ].join('; ');
        $('listed').hidden = within.length <= MOST_LISTED || listed.length < MOST_LISTED;
        $('not-scaled').hidden = !provenance() || config.own_brightness.includes(provenance());

        $('neighborhood').tBodies[0].replaceChildren(...rows.map(row => {
            const id = row.tess_id, needed = depthNeeded(row), lost = lightLost[id] ?? null, isTarget = id === target;
            const isCompared = compared.includes(id);
            const numbers = [row.Tmag?.toFixed(2) ?? '—', isTarget || depths === null ? '' : needed > 1 ? 'over 100%' : percent(needed), percent(depths?.[id])];
            return make('tr', {className: isCompared ? 'picked' : ''},
                make('td', {}, isTarget ? `${id} (target)` : star(id) ? link(id, address(urls.page, id)) : String(id)),
                make('td', {className: 'number'}, isTarget || row.separation === null ? '' : `${row.separation.toFixed(0)}″`),
                make('td', {}, isTarget ? '' : row.direction ?? ''),
                ...numbers.map(text => make('td', {className: 'number'}, text)),
                make('td', {className: 'number'}, make(lost !== null && lost === most ? 'b' : 'span', {textContent: percent(lost)})),
                make('td', {}, databaseText(id)),
                make('td', {}, ...signalsCell(id)),
                make('td', {className: 'nowrap'}, ...(isTarget ? [] : [make('span', {className: 'tools'}, ...tools(id)), make('button', {
                    type: 'button',
                    className: `small${isCompared ? ' secondary' : ''}`,
                    textContent: isCompared ? 'Close' : 'Compare',
                    disabled: !star(id) || !isCompared && compared.length === MOST_COMPARED,
                    title: !star(id) ? 'Add it to the database first' : !isCompared && compared.length === MOST_COMPARED ? `Close one of the ${MOST_COMPARED} first` : '',
                    onclick: () => compare(isCompared ? compared.filter(other => other !== id) : [...compared, id]),
                })])),
            );
        }));
    }

    async function findNeighbors() {
        $('mast').hidden = true;
        try {
            ({stars: neighbors} = await ask(urls.neighbors));
        } catch (error) {
            neighbors = [];
            $('mast').replaceChildren(`Only the stars in the database are listed: ${error.message}. `, textButton('Try again', () => { neighbors = null; drawNeighborhood(); findNeighbors(); }));
            $('mast').hidden = false;
        }
        drawNeighborhood();
    }

    // Measures the eclipse depths with what is selected: the ephemeris, the provenance and the times in view:
    let measured = '';
    async function measure() {
        const {bjd0, period} = ephemeris() ?? {};
        const query = period && provenance() ? new URLSearchParams({provenance: provenance(), bjd0: bjd0 ?? 0, period, ...view}).toString() : '';
        if (query === measured && depths !== null) {
            return;
        }
        measured = query;
        try {
            const answer = query ? await ask(`${urls.depths}?${query}`) : {depths: {}, light_lost: {}, lined_up: null, signal_depth: null, signal_provenance: null, dilution: null};
            if (query !== measured) {
                return;  // something else was selected meanwhile
            }
            depths = answer.depths;
            lightLost = answer.light_lost;
            linedUp = answer.lined_up;
            signalDepth = answer.signal_depth;
            signalProvenance = answer.signal_provenance;
            signalDilution = answer.dilution;
        } catch (error) {
            depths ??= {};
            say('error', `The eclipse depths could not be measured: ${error.message}`);
        }
        $('smeared').hidden = linedUp === null;
        drawNeighborhood();
        drawHeads();
    }

    // Adds a star to the database, or syndicates its data, and shows in its row how far that is:
    async function run(id, kinds) {
        try {
            for (const kind of kinds) {
                jobs.set(id, {kind, text: kind === 'add' ? 'looking up…' : 'syndicating…'});
                drawNeighborhood();
                drawOwnTools();
                let job = await ask(urls[kind], {tess_id: id});
                while (job.state === 'running') {
                    const step = job.steps.at(-1);
                    if (step) {
                        jobs.set(id, {kind, text: `${step}…` + (job.items_total ? ` ${job.items_done ?? 0} of ${job.items_total}` : '')});
                        drawNeighborhood();
                    }
                    await sleep(1000);
                    job = await ask(job.url);
                }
                const messages = job.messages.map(([, text]) => text);
                say(job.state !== 'done' ? 'error' : job.messages.some(([level]) => level === 'warning') ? 'warning' : 'success', ...messages);
                if (job.state !== 'done') {
                    break;
                }
            }
        } catch (error) {
            say('error', `TIC ${id}: ${error.message}`);
        }
        jobs.delete(id);
        for (const key of curves.keys()) {
            if (key.startsWith(`${id} `)) {
                curves.delete(key);
            }
        }
        columns.get(id)?.forget();
        measured = '';
        await refresh();
    }

    function drawOwnTools() {
        $('own-tools').replaceChildren(...tools(target), tool('page', 'TIC page', address(urls.page, target)));
    }


    // The plots: a column for each star, whose times, phases and mouse pointers move together

    const curves = new Map();  // light curves, by TESS ID and provenance
    let view = null;  // the times in view, or null if it is all of them
    let everything = null;  // all times, of all stars that are shown

    // the models that are the same in all columns, and which of their properties are:
    const COMMON = {
        'time-range': ['start', 'end'],
        'phase-range': ['start', 'end'],
        'time-cursor': ['location'],
        'phase-cursor': ['location'],
    };

    async function lightCurve(id, name) {
        const key = `${id} ${name}`;
        if (!curves.has(key)) {
            const response = await fetch(address(urls.lightcurve, id, name));
            if (!response.ok) {
                throw new Error(`${response.status} ${response.statusText}`);
            }
            curves.set(key, Phasing.read(await response.arrayBuffer()));
        }
        return curves.get(key);
    }

    let following = false;
    function together(change) {  // changes the columns without them following each other
        following = true;
        try {
            change();
        } finally {
            following = false;
        }
    }

    // A column of the page with the plots of a star. It takes its place at once, but the plots are only
    // seen when they are drawn (.drawing), so that no empty ones flash by:
    function makeColumn(id) {
        const column = {id, curve: null, name: null, models: null, removed: false};
        const box = make('div', {className: 'drawing'});
        const plots = make('div', {className: 'plots'});
        Object.assign(column, {head: make('h2'), line: make('p'), note: make('p'), plots, box});
        box.append(column.head, column.line, plots, column.note);
        $('columns').append(box);

        const embedded = Bokeh.embed.embed_item(config.plots, plots).then(views => {
            const {document} = views.roots[0].model;
            column.models = name => document.get_model_by_name(name);
            for (const [name, properties] of Object.entries(COMMON)) {
                for (const property of properties) {
                    column.models(name).properties[property].change.connect(() => follow(column, name, properties));
                }
            }
            column.remove = () => {
                column.removed = true;
                views.roots.forEach(root => root.remove());
                Bokeh.documents.splice(Bokeh.documents.indexOf(document), 1);
                box.remove();
            };
        });
        column.remove = () => {  // before the plots are there
            column.removed = true;
            box.remove();
        };
        column.forget = () => { column.name = null; };

        // shows the light curve of the selected provenance, if the star has one:
        column.show = async () => {
            const name = provenance();
            if (column.name === name) {
                return;
            }
            column.name = name;
            const isCurrent = () => !column.removed && column.name === name;
            let curve = null, problem = null;
            try {
                await embedded;
                curve = has(id, name) ? await lightCurve(id, name) : null;
            } catch (error) {
                console.error(error);
                problem = `The ${name} light curve could not be loaded: ${error.message}.`;
                if (isCurrent()) {
                    column.name = null;
                }
            }
            if (column.removed || column.name !== null && column.name !== name) {
                return;  // closed or switched meanwhile
            }
            column.curve = curve;
            plots.hidden = curve === null;
            if (curve !== null) {
                column.models('light-curve').data = {time: curve.time, flux: curve.flux};
                column.limits = Phasing.fluxLimits(curve);
                fitTimes();
                fitFluxes();
                column.phase();
                await Phasing.painted();
            } else {
                const {provenances} = star(id);
                column.note.textContent = problem ?? (provenances.length ? `No ${name} light curve; it has ${provenances.join(', ')}.` : `No light curves yet; syndicate its data ${id === target ? 'with the button at the top' : 'in the table above'}.`);
            }
            box.classList.remove('drawing');
        };

        column.phase = () => {
            const {bjd0, period} = ephemeris() ?? {};
            const {inView, ...phased} = Phasing.fold(column.curve, column.models('time-range'), {bjd0: bjd0 ?? 0, period});
            const [, opacity] = config.opacities.find(([points]) => inView >= points);
            column.models('phased-points').setv({fill_alpha: opacity, line_alpha: opacity});
            column.models('phased').data = phased;
            column.note.textContent = `${Phasing.describe(inView, column.curve.time.length, period)}.`;
        };
        return column;
    }

    const drawn = () => [...columns.values()].filter(({curve}) => curve !== null);

    // One column was zoomed, panned or pointed at; the others follow:
    function follow(column, name, properties) {
        if (following) {
            return;
        }
        const from = column.models(name);
        together(() => drawn().filter(other => other !== column).forEach(other => {
            other.models(name).setv(Object.fromEntries(properties.map(property => [property, from[property]])));
        }));
        if (name === 'time-range') {
            const {start, end} = from;
            view = start === everything?.start && end === everything.end ? null : {start, end};
            phase();
        }
    }

    // Phases what is in view, once per frame, and measures it once the zooming is over:
    let waiting = false, timer = null;
    function phase() {
        if (!waiting) {
            waiting = true;
            requestAnimationFrame(() => {
                waiting = false;
                drawn().forEach(column => column.phase());
            });
        }
        clearTimeout(timer);
        timer = setTimeout(measure, 300);
    }

    function zoomTo([start, end]) {
        view = {start, end};
        fitTimes();
        phase();
    }

    function fitTimes() {
        const first = Math.min(...drawn().map(({curve}) => curve.first)), last = Math.max(...drawn().map(({curve}) => curve.last));
        const margin = 0.02 * (last - first) || 1;
        everything = {start: first - margin, end: last + margin};
        together(() => drawn().forEach(({models}) => {
            models('time-range').setv({...everything, ...view, reset_start: everything.start, reset_end: everything.end});
        }));
    }

    function fitFluxes() {
        const limits = drawn().map(({limits}) => limits);
        const common = [Math.min(...limits.map(([lowest]) => lowest)), Math.max(...limits.map(([, highest]) => highest))];
        drawn().forEach(({models, limits}) => {
            const [start, end] = $('scale').value === 'same' ? common : limits;
            ['flux-range', 'phased-flux-range'].forEach(name => models(name).setv({start, end, reset_start: start, reset_end: end}));
        });
    }

    function drawColumns() {
        for (const [id, column] of columns) {
            if (!shown().includes(id)) {
                column.remove();
                columns.delete(id);
            }
        }
        for (const id of shown()) {
            if (!columns.has(id)) {
                columns.set(id, makeColumn(id));
            }
            columns.get(id).show();
        }
        $('scale-label').hidden = compared.length === 0;
    }

    // What is above the plots of each star:
    function drawHeads() {
        for (const {id, head, line} of columns.values()) {
            const row = star(id), same = counterpart(id), isTarget = id === target;
            const parts = [`TIC ${id} `];
            if (!isTarget && row.provenances.length) {
                parts.push(make('span', {className: 'tools'}, tool('ephemerides', 'Ephemerides', address(urls.ephemerides, id))));
            }
            if (same) {
                const isFalse = same.disposition === 'false_positive';
                parts.push(make('span', {
                    className: `badge${same.origin ? ' badge-origin' : isFalse ? ' badge-false' : ''}`,
                    textContent: same.origin ? `Origin${same.disposition === 'confirmed' ? '' : `, ${same.label}`}` : capitalized(same.label),
                }));
            }
            if (signal() && ephemeris() && !same?.origin && (compared.length || isLinked(target))) {
                const isSettled = signal().settled;
                parts.push(make('button', {
                    type: 'button', className: isSettled ? 'link-button' : 'small', textContent: isSettled ? 'set as origin' : 'Set as origin', onclick: () => askOrigin(id),
                }));
            }
            head.replaceChildren(...parts);

            const lost = lightLost[id] ?? null;
            line.textContent = [
                `Tmag ${row.Tmag?.toFixed(2) ?? 'unknown'}` + (isTarget || row.separation === null ? '' : `, ${row.separation.toFixed(0)}″ ${row.direction}`),
                ...(depths?.[id] == null ? [] : [`depth ${percent(depths[id])}` + (lost === null ? '' : `, light lost ${percent(lost)}`)]),
            ].join('; ') + '.';
        }
    }

    // Compares the TIC with these stars; a star without the selected provenance switches to one that all have:
    function compare(ids) {
        compared = ids;
        choices();
        if (!shown().every(id => has(id, provenance()))) {
            const common = star(target).provenances.find(name => shown().every(id => has(id, name)));
            if (common) {
                $('provenance').value = common;
                view = null;
            }
        }
        redraw();
    }


    // What can be selected: the provenances and ephemerides of the TIC and of the stars that go with it

    function choices(selected) {
        const names = [...new Set(shown().flatMap(id => star(id).provenances))];
        select($('provenance'), names.map(name => {
            const without = shown().filter(id => star(id).provenances.length && !has(id, name));
            return make('option', {value: name, textContent: name + (without.length ? ` (not on ${without.join(', ')})` : '')});
        }));
        $('provenance').parentNode.hidden = names.length === 0;

        const stars = [...new Set([...shown(), ...linked().map(({tess_id}) => tess_id)])].map(star).filter(({ephemerides}) => ephemerides.length);
        select($('ephemeris'), stars.map(({tess_id, ephemerides, signals}) => make('optgroup', {label: `TIC ${tess_id}`}, ...ephemerides.map(({id, text}) => {
            const users = signals.filter(({ephemeris}) => ephemeris === id).map(found => `signal ${found.signal}`);
            return make('option', {value: id, textContent: [text, ...users].join(', ')});
        }))), selected);
        $('ephemeris').parentNode.hidden = stars.length === 0;
    }

    // Linked stars show one signal, so all of them get the ephemeris:
    function drawUse() {
        $('use').hidden = !signal() || !ephemeris();
        if (!$('use').hidden) {
            const signals = signal().group ? linked() : [{tess_id: target, ...signal()}];
            const isTheirs = signals.some(({tess_id}) => star(tess_id).ephemerides.includes(ephemeris()));
            $('use').textContent = signal().group ? 'Use for all linked stars' : `Use for signal ${signal().signal}`;
            $('use').disabled = !isTheirs || signals.every(({eb}) => ephemeris().used_by.includes(eb));
            $('use').title = isTheirs ? '' : 'Only an ephemeris of this TIC or of a star that is linked to it.';
        }
    }

    // The address follows what is shown, so that the page can be reloaded or shared:
    function drawAddress() {
        const {signals, provenances} = star(target);
        const query = new URLSearchParams({
            ...(signals.length > 1 ? {signal: signal().signal} : {}),
            ...(provenance() && provenance() !== provenances[0] ? {provenance: provenance()} : {}),
            ...(compared.length ? {compare: compared.join(',')} : {}),
        }).toString();
        history.replaceState(null, '', location.pathname + (query ? `?${query}` : ''));
    }

    function redraw() {
        drawSignals();
        drawOwnTools();
        drawColumns();
        drawHeads();
        drawUse();
        drawNeighborhood();
        drawAddress();
        if (drawn().length) {
            phase();
        } else {
            measure();
        }
    }

    // Draws the page again from a new state:
    function update(next) {
        const old = signal()?.ephemeris;
        state = next;
        if (!signal()) {
            chosen = star(target).signals[0]?.eb ?? null;
        }
        compared = compared.filter(star);
        choices(signal()?.ephemeris !== old ? signal()?.ephemeris : undefined);
        redraw();
    }

    async function refresh() {
        try {
            update(await ask(urls.triage));
        } catch (error) {
            say('error', error.message);
        }
    }


    // The changes

    const describe = ({tess_id, signal, text}) => `TIC ${tess_id}, signal ${signal}: ${text}.`;

    async function change(data) {
        try {
            const answer = await ask(urls.triage, data);
            update(answer.state);
            say('success', ...(answer.changes.length ? answer.changes.map(describe) : ['Nothing changed.']));
        } catch (error) {
            say('error', error.message);
        }
    }

    // The dialog, for the changes that go into the disposition log with a comment. `data` gives what to
    // send; with `preview`, the dialog lists what that would change:
    let sending = null;
    async function preview() {
        const {data} = sending, asked = sending.asked = Symbol();
        const show = (...children) => {
            if (sending?.asked === asked) {
                $('changes').replaceChildren(...children);
            }
        };
        $('send').disabled = true;
        try {
            const {changes} = await ask(urls.triage, [...data(), ['preview', '1']]);
            show(make('ul', {}, ...changes.map(({tess_id, signal, text}) => make('li', {}, make('b', {textContent: `TIC ${tess_id}, signal ${signal}: `}), text))));
            if (sending?.asked === asked) {
                $('send').disabled = false;
            }
        } catch (error) {
            show(make('p', {className: 'message message-error', textContent: error.message}));
        }
    }

    function openDialog(title, button, extra, data, hasPreview) {
        sending = {data};
        $('dialog-title').textContent = title;
        $('send').textContent = button;
        $('send').disabled = false;
        $('problem').textContent = '';
        $('changes').replaceChildren();
        $('extra').replaceChildren(...extra);
        $('each-star').hidden = !hasPreview;
        $('dialog').showModal();
        if (hasPreview) {
            preview();
        }
    }

    function askOrigin(id) {
        // the other stars that are compared, or have a signal like this one, but are not linked to it:
        const others = state.stars.map(({tess_id}) => tess_id).filter(other => other !== target && other !== id && !isLinked(other));
        const boxes = others.flatMap(other => {
            const same = counterpart(other), isSame = Boolean(same) && hasSameEpoch(same);
            if (!isSame && !compared.includes(other)) {
                return [];
            }
            const text = isSame ? `TIC ${other} has a signal with the same period and epoch: link it too` : `TIC ${other}: it shows the signal too`;
            return [make('label', {className: 'also'}, make('input', {type: 'checkbox', name: 'also', value: other, checked: isSame, onchange: preview}), text)];
        });
        openDialog(`Set TIC ${id} as the origin of the signal`, 'Set as origin', boxes, () => [
            ['action', 'origin'], ['eb', chosen], ['star', id], ['ephemeris', ephemeris().id],
            ...[...$('extra').querySelectorAll('input:checked')].map(({value}) => ['also', value]),
        ], true);
    }

    function askDisposition(found) {
        const date = make('input', {type: 'date', name: 'release_date', value: found.release_date ?? ''});
        const dateLabel = make('label', {className: 'field'}, 'Tentative release date; visitors do not see the signal while it has one ', date);
        const showDate = value => { dateLabel.hidden = !['staged', 'false_positive'].includes(value); };
        const radios = config.dispositions.map(([value, name]) => make('label', {}, make('input', {
            type: 'radio', name: 'disposition', value, checked: value === found.disposition, onchange: () => showDate(value),
        }), capitalized(name)));
        showDate(found.disposition);
        openDialog(`Change the disposition of TIC ${target}, signal ${found.signal}`, 'Save', [
            make('div', {className: 'radios'}, ...radios),
            dateLabel,
            make('p', {textContent: 'If the signal comes from another star, set that star as its origin instead; the dispositions then follow.'}),
        ], () => [
            ['action', 'disposition'], ['eb', found.eb], ['disposition', $('extra').querySelector('input[type=radio]:checked').value], ['release_date', date.value],
        ], false);
    }

    $('send').addEventListener('click', async () => {
        if (!$('comment').value.trim()) {
            $('problem').textContent = 'The change needs a comment.';
            $('comment').focus();
            return;
        }
        $('send').disabled = true;
        $('problem').textContent = '';
        try {
            const credit = [['reason', 'comment'], ['attribution', 'attribution'], ['reference', 'reference']].map(([name, id]) => [name, $(id).value]);
            const answer = await ask(urls.triage, [...sending.data(), ...credit]);
            $('dialog').close();
            for (const id of ['comment', 'attribution', 'reference']) {
                $(id).value = '';
            }
            update(answer.state);
            say('success', ...answer.changes.map(describe));
        } catch (error) {
            $('problem').textContent = error.message;
            $('send').disabled = false;
        }
    });
    $('cancel').addEventListener('click', () => $('dialog').close());
    $('dialog').addEventListener('close', () => { sending = null; });


    // Start

    $('radius').addEventListener('change', drawNeighborhood);
    $('faint').addEventListener('change', drawNeighborhood);
    $('scale').addEventListener('change', fitFluxes);
    $('lined-up').addEventListener('click', () => zoomTo(linedUp));
    $('provenance').addEventListener('change', () => { view = null; redraw(); });
    $('ephemeris').addEventListener('change', redraw);
    $('use').addEventListener('click', () => change({action: 'ephemeris', eb: chosen, ephemeris: ephemeris().id}));

    // an ephemeris may have been added on the ephemerides page, which opens next to this one:
    document.addEventListener('visibilitychange', () => {
        if (!document.hidden && !$('dialog').open && !jobs.size) {
            refresh();
        }
    });

    const {signals} = star(target);
    chosen = (signals.find(found => String(found.signal) === asked.get('signal')) ?? signals[0])?.eb ?? null;
    compared = [...new Set((asked.get('compare') ?? '').split(',').map(Number))].filter(id => id !== target && star(id)).slice(0, MOST_COMPARED);
    choices(signal()?.ephemeris);
    if (shown().some(id => has(id, asked.get('provenance')))) {
        $('provenance').value = asked.get('provenance');
    }
    redraw();
    findNeighbors();
})();
