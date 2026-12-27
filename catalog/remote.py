"""
Clients of remote services with timeouts, the errors that mean a remote service
did not answer properly, and the retries of requests that MAST fails; shared by
the metadata lookups (backend.py) and the light curve downloads (provenances.py).
"""

import logging
import time

from django.conf import settings
from requests.adapters import HTTPAdapter

from astroquery.exceptions import RemoteServiceError, TimeoutError as AstroqueryTimeout
from pyvo.dal import DALAccessError

logger = logging.getLogger(__name__)

# errors that mean a remote service did not answer properly; requests'
# exceptions (timeouts, refused connections, HTTP errors) are OSErrors,
# astroquery raises its own TimeoutError when MAST's portal keeps a query
# pending for too long, and pyvo, astroquery's client for SIMBAD, raises
# DALAccessErrors:
SERVICE_ERRORS = (OSError, RemoteServiceError, AstroqueryTimeout, DALAccessError)


class MASTError(OSError):
    """Raised when MAST does not do what it was asked for; an OSError, as requests' errors are."""


class TimeoutAdapter(HTTPAdapter):
    """Applies a fixed timeout to every request sent through a session."""

    def __init__(self, timeout, **kwargs):
        self.timeout = timeout
        super().__init__(**kwargs)

    def send(self, request, **kwargs):
        kwargs['timeout'] = self.timeout
        return super().send(request, **kwargs)


def with_timeout(query_class, timeout, query_timeout=None):
    """
    Instantiates an astroquery class whose requests all time out after `timeout`,
    a (connect, read) tuple in seconds; the read timeout is how long the server
    may send nothing, not how long a download may take as a whole. A MAST query that
    is still executing is given up after `query_timeout` seconds, by default
    settings.MAST_QUERY_TIMEOUT.
    """
    instance = query_class()
    adapter = TimeoutAdapter(timeout)
    instance._session.mount('https://', adapter)
    instance._session.mount('http://', adapter)
    if hasattr(instance, '_portal_api_connection'):
        # astroquery polls MAST queries that are still executing for up to 10 minutes by default:
        instance._portal_api_connection.TIMEOUT = query_timeout or settings.MAST_QUERY_TIMEOUT
    return instance


def ask_mast(request, task, progress):
    """
    Returns what `request()` returns. An overloaded MAST fails some requests and
    answers others, so a request that fails is made again: settings.MAST_ATTEMPTS
    times in all, settings.MAST_RETRY_DELAY seconds apart.

    Parameters
    ----------
    request : callable
        Asks MAST, and raises one of SERVICE_ERRORS if that fails.
    task : str
        What MAST is asked to do; it completes "MAST did not ..." in the messages.
    progress : progress.Progress
        Where to report the attempts that failed.

    Raises
    ------
    MASTError
        If the last attempt fails as well.
    """
    attempts = settings.MAST_ATTEMPTS
    for attempt in range(1, attempts + 1):
        try:
            return request()
        except SERVICE_ERRORS as error:
            logger.warning('MAST did not %s (attempt %d of %d): %s', task, attempt, attempts, error)
            if attempt == attempts:
                raise MASTError(f'MAST did not {task} in {attempts} attempts; the last error was: {error}') from error
            progress.note('warning', f'MAST did not {task} ({error}); trying again.')
        time.sleep(settings.MAST_RETRY_DELAY)
