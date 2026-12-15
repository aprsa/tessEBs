"""
Background jobs: tasks that can take longer than apache's page request, for example
syndicating light curves. A page request that long would time out at the proxy,
so the request only starts the job, which runs in a thread of the worker
process and records its progress in a models.Job row; the page polls the job
(views.ApiJobView) and shows its progress in a dialog.
"""

import logging
import threading

from django.conf import settings
from django.db import connections
from django.urls import reverse
from django.utils import timezone

from . import backend
from .models import EB, Job, TIC
from .progress import Progress

logger = logging.getLogger(__name__)

# what the dialog says a job does when the page shows a job that was started before
# it was opened (the buttons say it in their own words, as data-job-title):
TITLES = {
    'meta': 'Looking up the metadata of TIC {tess_id}',
    'syndicate': 'Syndicating the data of TIC {tess_id}',
}


class JobProgress(Progress):
    """Records the progress of a task in its Job, for the page that polls it."""

    def __init__(self, job):
        self.job = job

    def step(self, text, total=None):
        self.job.steps.append(text)
        self.job.items_done = None if total is None else 0
        self.job.items_total = total
        self._save()

    def advance(self, done):
        self.job.items_done = done
        self._save()

    def note(self, level, text):
        self.job.messages.append([level, text])
        self._save()

    def _save(self):
        self.job.save(update_fields=['steps', 'items_done', 'items_total', 'messages', 'updated'])


def refresh_meta(job, progress):
    """Adds the TIC, or refreshes its metadata; see TIC.update_meta."""

    try:
        _, changes, warnings = TIC.update_meta(job.tess_id, progress=progress, username=job.username or None)
    except backend.ServiceUnavailable as error:
        progress.note('error', f'{error}, so nothing was changed; please try again later.')
        return False
    except ValueError as error:  # the TIC is not in MAST
        progress.note('error', str(error))
        return False

    progress.note('success', f'TIC {job.tess_id}: ' + ('; '.join(changes) or 'metadata is up to date') + '.')
    for warning in warnings:
        progress.note('warning', warning)
    return True


def syndicate(job, progress, force_overwrite=False):
    """
    Syndicates the light curves of the TIC, attaches their periodograms and makes the
    plots of the TIC's pages that are missing (all of them anew with `force_overwrite`);
    see backend.syndicate_data.
    """

    tic = TIC.objects.get(tess_id=job.tess_id)
    try:
        tic.syndicate_data(force_overwrite=force_overwrite, progress=progress)
        tic.attach_spds_to_data(progress=progress)
        progress.step('Making the plots')
        tic.create_static_files(force_overwrite=force_overwrite)
        for eb in EB.objects.filter(tic=tic):
            eb.create_static_files(force_overwrite=force_overwrite)
    except backend.SERVICE_ERRORS as error:
        progress.note('error', (
            f'TIC {tic.tess_id}: MAST did not deliver the light curves ({error}). The files downloaded '
            'so far are kept, so syndicating again later continues where this stopped.'
        ))
        return False
    except ValueError as error:  # the TIC has no provenances
        progress.note('error', f'TIC {tic.tess_id}: {error}.')
        return False

    progress.note('success', f'TIC {tic.tess_id}: data syndicated.')
    return True


TASKS = {
    'meta': refresh_meta,
    'syndicate': syndicate,
}


def start(kind, tess_id, username='', background=True, **options):
    """
    Starts a job of the given kind (a key of TASKS) for a TIC, with `options` for
    its task, and returns it. In the background, a job of the same kind for the
    same TIC that is still running is returned instead of starting another one;
    otherwise, the job has run when this returns.
    """

    if background:
        running = Job.objects.running().filter(kind=kind, tess_id=tess_id).first()
        if running is not None:
            return running

    # finished jobs are kept for the record for a while:
    Job.objects.filter(updated__lt=timezone.now() - settings.JOB_KEEP_FOR).delete()
    job = Job.objects.create(kind=kind, tess_id=tess_id, username=username)
    if background:
        _run_in_background(_run, job.pk, options)
    else:
        _run(job.pk, options)
        job.refresh_from_db()
    return job


def _run_in_background(function, *args):
    """Runs function(*args) in a thread, which closes its own database connection when done."""

    def target():
        try:
            function(*args)
        finally:
            connections.close_all()  # only this thread's

    threading.Thread(target=target, name=f'job-{args[0]}', daemon=True).start()


def _run(job_id, options):
    """Runs the task of a job and records how it ended."""

    job = Job.objects.get(pk=job_id)
    progress = JobProgress(job)
    try:
        succeeded = TASKS[job.kind](job, progress, **options)
    except Exception as error:
        logger.exception('Job %s, the %s of TIC %s, failed', job.pk, job.get_kind_display(), job.tess_id)
        progress.note('error', f'TIC {job.tess_id}: the {job.get_kind_display()} failed unexpectedly ({error}); the details are in the server log.')
        succeeded = False

    job.state = 'done' if succeeded else 'failed'
    job.save(update_fields=['state', 'updated'])


def status(job):
    """What the page needs to show the progress of a job, as a dict for JSON."""

    state = job.state
    messages = list(job.messages)
    if job.is_stale:
        state = 'interrupted'
        messages.append(['error', (
            f'The {job.get_kind_display()} stopped reporting its progress, so it was most likely interrupted '
            '(say, by a server restart). Anything it downloaded is kept, so starting it again continues where it stopped.'
        )])

    return {
        'id': str(job.pk),
        'url': reverse('job', kwargs={'job_id': job.pk}),
        'kind': job.kind,
        'title': TITLES[job.kind].format(tess_id=job.tess_id),
        'tess_id': job.tess_id,
        'state': state,
        'steps': job.steps,
        'items_done': job.items_done,
        'items_total': job.items_total,
        'messages': messages,
    }
