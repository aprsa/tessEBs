"""
Django settings for tessEBs project.

Everything that differs between installations (secrets, database access, host
names) comes from environment variables, listed in .env.example. Outside docker
they are read from .env in the project root; inside docker, compose passes them
to the container.
"""

import os
from datetime import timedelta

from django.core.exceptions import ImproperlyConfigured
from dotenv import load_dotenv

# Build paths inside the project like this: os.path.join(BASE_DIR, ...)
BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# Outside docker, load environment variables from .env; note that `load_dotenv()`
# does *not* overwrite existing environment variables.

load_dotenv(os.path.join(BASE_DIR, '.env'))


def env(name, default=None):
    """Returns environment variable `name`; guards against missing values."""
    value = os.environ.get(name, default)
    if value is None:
        raise ImproperlyConfigured(f'{name} is not set; see .env.example')
    return value


def env_ints(name, default):
    """
    Returns environment variable `name`, positive whole numbers separated by spaces,
    as a tuple of as many numbers as `default` has; `default` if the variable is not
    set or is empty (docker compose passes the variables missing from .env as empty).
    """
    value = os.environ.get(name, '').strip()
    if not value:
        return default
    try:
        numbers = tuple(int(part) for part in value.split())
    except ValueError:
        numbers = ()
    if len(numbers) != len(default) or min(numbers) <= 0:
        expected = 'a positive whole number' if len(default) == 1 else f'{len(default)} positive whole numbers separated by spaces'
        raise ImproperlyConfigured(f'{name} must be {expected}, not {value!r}; see .env.example')
    return numbers


def env_int(name, default):
    """Returns environment variable `name`, a positive whole number; `default` if it is not set or is empty."""
    return env_ints(name, (default,))[0]


SECRET_KEY = env('DJANGO_SECRET_KEY')

# SECURITY WARNING: don't run with debug turned on in production!
DEBUG = env('DJANGO_DEBUG', '1') == '1'

ALLOWED_HOSTS = env('DJANGO_ALLOWED_HOSTS', 'localhost 127.0.0.1 [::1]').split()

# Application definition

INSTALLED_APPS = [
    'django.contrib.admin',
    'django.contrib.auth',
    'django.contrib.contenttypes',
    'django.contrib.sessions',
    'django.contrib.messages',
    'django.contrib.staticfiles',
    'catalog.apps.CatalogConfig',
    'axes',
]

if DEBUG:
    INSTALLED_APPS += [
        'mod_wsgi.express',
    ]

MIDDLEWARE = [
    'django.middleware.security.SecurityMiddleware',
    'django.contrib.sessions.middleware.SessionMiddleware',
    'django.middleware.common.CommonMiddleware',
    'django.middleware.csrf.CsrfViewMiddleware',
    'django.contrib.auth.middleware.AuthenticationMiddleware',
    'django.contrib.messages.middleware.MessageMiddleware',
    'django.middleware.clickjacking.XFrameOptionsMiddleware',
    'axes.middleware.AxesMiddleware',  # has to be the last one
]

ROOT_URLCONF = 'tessEBs.urls'

TEMPLATES = [
    {
        'BACKEND': 'django.template.backends.django.DjangoTemplates',
        'DIRS': [],
        'APP_DIRS': True,
        'OPTIONS': {
            'context_processors': [
                'django.template.context_processors.debug',
                'django.template.context_processors.request',
                'django.contrib.auth.context_processors.auth',
                'django.contrib.messages.context_processors.messages',
            ],
        },
    },
]

WSGI_APPLICATION = 'tessEBs.wsgi.application'

DATABASES = {
    'default': {
        'ENGINE': 'django.db.backends.mysql',  # mariadb (or mysql)
        'NAME': env('MYSQL_DATABASE'),
        'USER': env('MYSQL_USER'),
        'PASSWORD': env('MYSQL_PASSWORD'),
        # a unix socket path or a host name; empty means the default local socket:
        'HOST': env('DB_HOST', ''),
        # the TCP port, used only with a host name; empty means the default port:
        'PORT': env('DB_PORT', ''),
    }
}

# Failed logins (django-axes): after AXES_FAILURE_LIMIT of them from the same address,
# logins from it are refused for AXES_COOLOFF_TIME hours, also with the right password:

AUTHENTICATION_BACKENDS = [
    'axes.backends.AxesStandaloneBackend',  # has to be the first one
    'django.contrib.auth.backends.ModelBackend',
]

AXES_FAILURE_LIMIT = 5
AXES_COOLOFF_TIME = 2
AXES_RESET_ON_SUCCESS = True
AXES_LOCKOUT_TEMPLATE = 'registration/lockout.html'
AXES_CLIENT_IP_CALLABLE = 'catalog.client.client_address'

# Password validation
# https://docs.djangoproject.com/en/3.0/ref/settings/#auth-password-validators

AUTH_PASSWORD_VALIDATORS = [
    {
        'NAME': 'django.contrib.auth.password_validation.UserAttributeSimilarityValidator',
    },
    {
        'NAME': 'django.contrib.auth.password_validation.MinimumLengthValidator',
    },
    {
        'NAME': 'django.contrib.auth.password_validation.CommonPasswordValidator',
    },
    {
        'NAME': 'django.contrib.auth.password_validation.NumericPasswordValidator',
    },
]

DEFAULT_AUTO_FIELD = 'django.db.models.AutoField'

# Internationalization
# https://docs.djangoproject.com/en/3.0/topics/i18n/

LANGUAGE_CODE = 'en-us'

TIME_ZONE = 'UTC'

USE_I18N = True

USE_TZ = True

LOGGING = {
    'version': 1,
    'disable_existing_loggers': False,
    'handlers': {
        'console': {
            'class': 'logging.StreamHandler',
        },
    },
    'root': {
        'handlers': ['console'],
        'level': 'WARNING',
    },
    'loggers': {
        'django': {
            'handlers': ['console'],
            'level': 'WARNING',
        },
        'django.request': {
            'handlers': ['console'],
            'level': 'ERROR',
            'propagate': True,
        },
    },
}


# Static files (CSS, JavaScript, Images)
# https://docs.djangoproject.com/en/3.0/howto/static-files/

STATIC_ROOT = os.path.join(BASE_DIR, 'static')
STATIC_URL = '/static/'

# the local TIC - Gaia DR2 - DR3 crossmatch (SQLite) that Gaia DR3 ids are looked up in;
# a relative path is relative to the project root:
TIC_GAIA_XMATCH = os.path.join(BASE_DIR, env('TIC_GAIA_XMATCH'))

# the directory with the light curves of the FFI EBs, which are not at MAST (see
# provenances.VUFFIEBProvenance), also relative to the project root; empty if this
# installation does not have them, and then they cannot be syndicated:
VU_FFIEB_DATA = env('VU_FFIEB_DATA', '') and os.path.join(BASE_DIR, env('VU_FFIEB_DATA'))

# a directory with light curve files that were downloaded from MAST in bulk, so that
# they are not downloaded again (see provenances.mast_data_files), also relative to the
# project root; empty if this installation has none:
MAST_DATA = env('MAST_DATA', '') and os.path.join(BASE_DIR, env('MAST_DATA'))

# Timeouts (see .env.example). Remote services get (connect, read) timeouts in
# seconds; the read timeout is how long a server may send nothing, not how long
# a request may take as a whole. An overloaded MAST can take more than a minute to
# answer a search, and gives up on one by itself after 90 seconds.

# metadata lookups:
MAST_LOOKUP_TIMEOUT = env_ints('MAST_LOOKUP_TIMEOUT', (10, 180))
SIMBAD_TIMEOUT = env_ints('SIMBAD_TIMEOUT', (5, 5))

# light curve downloads, and the searches for them:
MAST_DOWNLOAD_TIMEOUT = env_ints('MAST_DOWNLOAD_TIMEOUT', (10, 180))

# how many seconds astroquery keeps polling a MAST portal query that is still
# executing (astroquery's default is 600), in lookups and downloads alike; it also
# throws away an answer that took longer, so this is more than the read timeouts:
MAST_QUERY_TIMEOUT = env_int('MAST_QUERY_TIMEOUT', 300)

# how often in all (and how many seconds apart) a request that MAST fails is made:
MAST_ATTEMPTS = env_int('MAST_ATTEMPTS', 5)
MAST_RETRY_DELAY = env_int('MAST_RETRY_DELAY', 5)

# background jobs: a running job that has not updated its row for this long was
# interrupted, say by a restart, and finished jobs are kept for the record this long.
# A job can wait for MAST for MAST_QUERY_TIMEOUT plus a read timeout without an update:
JOB_STALE_AFTER = timedelta(minutes=env_int('JOB_STALE_MINUTES', 10))
JOB_KEEP_FOR = timedelta(days=env_int('JOB_KEEP_DAYS', 30))

# the browser sends the login and csrf cookies over https only; the development server has no https:
SESSION_COOKIE_SECURE = CSRF_COOKIE_SECURE = not DEBUG

SECURE_PROXY_SSL_HEADER = ('HTTP_X_FORWARDED_PROTO', 'https')
USE_X_FORWARDED_HOST = True
