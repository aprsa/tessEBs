"""
Clients of remote services with timeouts, and the errors that mean a remote
service did not answer properly; shared by the metadata lookups (backend.py)
and the light curve downloads (provenances.py).
"""

from django.conf import settings
from requests.adapters import HTTPAdapter

from astroquery.exceptions import RemoteServiceError, TimeoutError as AstroqueryTimeout
from pyvo.dal import DALAccessError

# errors that mean a remote service did not answer properly; requests'
# exceptions (timeouts, refused connections, HTTP errors) are OSErrors,
# astroquery raises its own TimeoutError when MAST's portal keeps a query
# pending for too long, and pyvo, astroquery's client for SIMBAD, raises
# DALAccessErrors:
SERVICE_ERRORS = (OSError, RemoteServiceError, AstroqueryTimeout, DALAccessError)


class TimeoutAdapter(HTTPAdapter):
    """Applies a fixed timeout to every request sent through a session."""

    def __init__(self, timeout, **kwargs):
        self.timeout = timeout
        super().__init__(**kwargs)

    def send(self, request, **kwargs):
        kwargs['timeout'] = self.timeout
        return super().send(request, **kwargs)


def with_timeout(query_class, timeout):
    """
    Instantiates an astroquery class whose requests all time out after `timeout`,
    a (connect, read) tuple in seconds; the read timeout is how long the server
    may send nothing, not how long a download may take as a whole.
    """
    instance = query_class()
    adapter = TimeoutAdapter(timeout)
    instance._session.mount('https://', adapter)
    instance._session.mount('http://', adapter)
    if hasattr(instance, '_portal_api_connection'):
        # astroquery polls MAST queries that are still executing for up to 10 minutes by default:
        instance._portal_api_connection.TIMEOUT = settings.MAST_QUERY_TIMEOUT
    return instance
