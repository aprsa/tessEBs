"""The address of the visitor behind a request, which the limit on failed logins goes by (see settings.py)."""

from ipaddress import ip_address


def client_address(request):
    """
    The IP address that a request came from. Behind the reverse proxy every connection
    comes from the proxy, which adds the visitor's address to the X-Forwarded-For header
    as the last one; any others before it were sent by the visitor, and can be made up.
    """
    forwarded = request.META.get('HTTP_X_FORWARDED_FOR', '').rpartition(',')[2].strip()
    try:
        return str(ip_address(forwarded))
    except ValueError:  # there is no proxy, as in development
        return request.META.get('REMOTE_ADDR')
