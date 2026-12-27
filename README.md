# TESS eclipsing binary catalog (tessEBs)

This code utilizes [django](https://www.djangoproject.com/) to create and maintain the TESS eclipsing binary catalog backbone. The database backend is [mariadb](https://mariadb.org/). It is written and maintained by Andrej Prsa and the TESS Eclipsing Binary Working Group. The associated paper is [ApJS 258, 16, 2022](https://ui.adsabs.harvard.edu/abs/2022ApJS..258...16P/abstract).

## Deploying a dockerized version

The tessEBs backend and website can be run from docker containers: the database runs on the mariadb LTS image (12.3) and the website on python:3.14-trixie, with the Python packages installed from the pinned `requirements.txt` and served by uwsgi.

To build and deploy a dockerized tessEBs image, create `.env` with the settings of this installation (see [Settings](#settings) below), then issue:

```bash
docker compose up --build -d
```

By default the image is built from the `main` branch on github (production); `TESSEBS_SOURCE`, `TESSEBS_REMOTE` and `TESSEBS_REF` select another source (see [Settings](#settings)). For example, to build and run the local checkout:

```bash
TESSEBS_SOURCE=local docker compose up --build -d
```

The image holds no secrets: docker compose passes the settings from `.env` to the containers when they start.

The website is published on `127.0.0.1:8080`, so only the host itself can reach it; a reverse proxy (such as apache) serves it to the world. Mariadb publishes no port: the django container, and virtual environments on the host, connect through its socket in `/tmp/tessEBs/mysqld/`.

Mariadb keeps the database files in a docker volume; to keep them in a directory on the host instead, set `TESSEBS_DBDATA` in `.env` (for example, `TESSEBS_DBDATA=./dbdata`). When the database is empty (a new deployment, or after `docker compose down -v`), mariadb loads the dumps that are in `dbinit/` (`*.sql` or `*.sql.gz`); put the latest dump there to build the database from scratch, then run `manage.py migrate`.

## Database structure

The database structure is defined in `catalog/models.py`. The main tables are:

| Table  | Content |
| -----  | ------- |
| TIC    | TESS Input Catalog -- basic properties of the target, and the sectors it was observed in |
| EB     | Eclipsing Binary entry -- basic properties of the eclipsing binary star |
| Provenance | Data origin -- mission or high level science product (HLSP) deliverable |
| Sector | TESS sector -- basic sector properties, such as time span and per-camera R.A., Dec and roll |
| Origin | Database entry origin -- who contributed the target candidate to the catalog |
| BLS_run | Box Least Squares run -- the results of the BLS period search algorithm |
| Ephemeris | Proposed ephemeris -- eclipse BJD and orbital period |
| EphemerisSource | Source of the proposed ephemeris -- the code used or the author of the manual override |
| Comment | Catalog entry comment -- anything pertinent about the specific eclipsing binary star |

## Installation

The tessEBs backend requires python 3.12+. The deployed versions are pinned in `requirements.txt` (currently python 3.14 and django 6.1).

To deploy the database (and the website) locally:

* initialize a virtual environment
* install the python packages with `pip install -r requirements-dev.txt`, and mariadb
* create an empty `tessEBs` database
* copy `.env.example` to `.env` and fill it in (see [Settings](#settings) below)
* run top-level `manage.py` to make all database migrations.

### Settings

Everything that differs between installations (secrets, database access, host names) is set by environment variables, kept in `.env` in the project root. `.env` is never committed; start from the template, which lists and explains all variables:

```bash
cp .env.example .env
```

docker compose reads `.env` automatically, and so does django when it runs outside docker (`manage.py`, `runmodwsgi`). A variable that is already set in the shell takes precedence over `.env`. Put secrets and passwords in single quotes, so that no character in them is special.

| Variable | Default | Meaning |
|----------|---------|---------|
| `DJANGO_SECRET_KEY` | required | django's secret key, a long random string; for example, the output of `python -c "import secrets; print(secrets.token_urlsafe(50))"` |
| `DJANGO_ALLOWED_HOSTS` | `localhost 127.0.0.1 [::1]` | host names that the site answers to, separated by spaces; keep `localhost`, which the docker healthcheck uses |
| `DJANGO_DEBUG` | `1` | debug mode (`1` or `0`) when django runs outside docker; docker always runs with `0` |
| `MYSQL_DATABASE` | required | name of the database; docker compose creates it, and the user below, when mariadb starts on an empty database |
| `MYSQL_USER` | required | database user with full access to the database |
| `MYSQL_PASSWORD` | required | password of that user |
| `MYSQL_ROOT_PASSWORD` | required by docker | mariadb root password; only the mariadb container uses it |
| `DB_HOST` | the local socket | where django finds the database outside docker: a unix socket or a host name; `/tmp/tessEBs/mysqld/mysqld.sock` is the socket of the dockerized mariadb, and without `DB_HOST` django connects to a mariadb installed on the host |
| `DB_PORT` | `3306` | TCP port of the database; used only when `DB_HOST` is a host name |
| `VU_FFIEB_DATA` | none | directory with the light curves of the FFI EBs (the VU_FFIEB provenance), which are not at MAST |
| `MAST_DATA` | none | directory with light curve files that were downloaded from MAST in bulk (see [below](#syndicating-files-that-were-downloaded-in-bulk)) |
| `TESSEBS_SOURCE` | `git` | where docker gets the code: `git` builds `TESSEBS_REF` of `TESSEBS_REMOTE`; `local` builds the local checkout as it is, uncommitted changes included (development) |
| `TESSEBS_REMOTE` | `https://github.com/aprsa/tessEBs.git` | repository that docker builds from, such as a fork |
| `TESSEBS_REF` | `main` | branch (or tag) that docker builds |
| `TESSEBS_DBDATA` | `dbdata` (a docker volume) | where mariadb keeps the database files: a docker volume, or a directory on the host, such as `./dbdata` |

The timeouts are optional. Remote services get two timeouts in seconds, separated by a space: how long to wait for a connection, and how long the server may then send nothing (not how long a request may take as a whole).

| Variable | Default | Meaning |
|----------|---------|---------|
| `MAST_LOOKUP_TIMEOUT` | `10 180` | timeouts of metadata lookups at MAST; an overloaded MAST can take more than a minute to answer a search, and gives up on one by itself after 90 seconds |
| `SIMBAD_TIMEOUT` | `5 5` | timeouts of metadata lookups at SIMBAD (each mirror) |
| `MAST_DOWNLOAD_TIMEOUT` | `10 180` | timeouts of light curve downloads from MAST, and of the searches for them |
| `MAST_QUERY_TIMEOUT` | `300` | seconds that astroquery waits for a MAST query that is still executing (astroquery's own default is 600); it also throws away an answer that took longer, so keep it above the read timeouts |
| `MAST_ATTEMPTS` | `5` | how often in all a request that MAST fails is made before the lookup or the syndication gives up |
| `MAST_RETRY_DELAY` | `5` | seconds between those attempts |
| `JOB_STALE_MINUTES` | `10` | minutes after which a running background job that has not reported its progress counts as interrupted; keep it above `MAST_QUERY_TIMEOUT` plus a read timeout of MAST |
| `JOB_KEEP_DAYS` | `30` | days that finished background jobs are kept for the record |

### Failed logins

After five failed logins from the same address, logging in from it is refused until two hours have passed since the last attempt. That is done by [django-axes](https://django-axes.readthedocs.io/), with the settings `AXES_...` in `tessEBs/settings.py`. To let somebody in sooner, delete their entries under "Access attempts" in the admin, or issue:

```bash
bash (venv)$ ./manage.py axes_reset_ip 198.51.100.7
```

Behind a reverse proxy, the address is the last one in the `X-Forwarded-For` header, where the proxy has to put it (apache's `mod_proxy` does).

## Running a server:

The current development setup is using django's own server; to run, do (as regular user):
```bash
bash$ source /path/to/venv/bin/activate
bash$ cd /path/to/root/dir
bash$ ./manage.py runmodwsgi --reload-on-changes
```

## Interfacing the catalog using command line interface (CLI)

The admin interface is fully functional and entries can be added through the admin web form; for bulk ingestion that is of course impractical. To use CLI, use the top-level `manage.py` under the appropriate environment:

```bash
bash$ source /path/to/venv/bin/activate
bash (venv)$ ./manage.py shell
```

### Adding TIC entries to the database

The preferred way to add a new TIC entry is to use a class method `from_mast()` to import it from MAST. It takes `tess_id` as a required argument; it can optionally also download data and create static files:
```python
>>> tic = TIC.from_mast(
...     tess_id=1234567890
...     syndicate_data=True,
...     attach_spd_data=True,
...     create_static=True,
...     static_dir='static/catalog')
```
This will query MAST for all TIC parameters, download data to the local directory,  create static files (timeseries and spectral power density figures), and store them under `static_dir`.

Alternatively, we can instantiate a `TIC`-class object by passing all relevant parameters:
```python
>>> from catalog.models import TIC
>>> tic = TIC(
...     tess_id=1234567890,
...     ra=123.456789,
...     dec=12.3456789,
...     glon=123.456789,
...     glat=12.3456789,
...     Tmag=12.34,
...     teff=12345,
...     logg=3.45,
...     abun=0.123,
...     pmra=0.123,
...     pmdec=0.123,
...     gaia_id=123456789012345
... )
>>> tic.save()
```
If a proposed ephemeris is available, the TIC can also be added to triage by using the `add_to_triage()` class method. It takes three arguments: `tess_id`, `ephemeris` and `source`. The `ephemeris` and `source` parameters can be either dictionaries or database model instances. For example:

```python
>>> from catalog.models import TIC, EphemerisSource
>>> tess_id = 7720507
>>> ephemeris = {
...     'bjd0': 1984.533246,
...     'period': 1.577347,
... }
>>> source = EphemerisSource.objects.filter(model='QATS', version='1.0')[0]
>>> tic = TIC.add_to_triage(tess_id=tess_id, ephemeris=ephemeris, source=source)
```
### Updating data provenances

MAST regularly adds high level science products (HLSP); the TESS EB catalog keeps a reference to all available provenances. To update the list for all EBs that are in the catalog, issue:
```python
>>> from catalog.models import EB
>>> ebs = EB.objects.filter(disposition='confirmed')
>>> tics = [eb.tic for eb in ebs]
>>> for tic in tics:
...    tic.update_provenances()
```

### Syndicating files that were downloaded in bulk

Syndicating a TIC downloads its light curves from MAST. For many TICs it is faster to download the files first and then point `MAST_DATA` (in `.env`) to their directory. The files have to keep the names that MAST gave them, and to be in a subdirectory of their provenance's directory, such as one for each sector: `QLP/s0075/hlsp_qlp_tess_ffi_s0075-0000000123456789_tess_v02_llc.fits`.

A syndication still asks MAST which light curves it has, but only downloads those that are not in `MAST_DATA`. With `prefer_local=True` it does not ask, and takes the files in `MAST_DATA` to be all there are; it still turns to MAST for the provenances of a TIC that `MAST_DATA` has nothing of:
```python
>>> from catalog.models import TIC
>>> tic = TIC.objects.get(tess_id=123456789)
>>> tic.syndicate_data(prefer_local=True)
>>> tic.attach_spds_to_data()
```

### Changing the disposition of an EB

Every EB has a disposition: it is a `candidate`, `staged` (only shown to users who are logged in, until its data are released), `confirmed` or a `false_positive`. The confirmed EBs are the catalog. The disposition is changed by adding an entry to the disposition log of the EB, which says why; do not set `EB.disposition` itself. Curators can do that on the triage page of the TIC, and scripts can do:
```python
>>> from catalog.models import EB, DispositionEntry
>>> eb = EB.objects.get(tic__tess_id=237117591, signal_id=1)
>>> DispositionEntry.objects.create(
...     eb=eb,
...     disposition='false_positive',
...     reason='The eclipses are deeper on TIC 237117602, 45 arcsec away.',
...     attribution='A. Colleague, Some University',
...     reference='priv. comm.',
... )
```
Comments, attributions and references are shown to everyone on the page of the TIC. Only users who are logged in see who added an entry.

A staged EB can have a tentative release date, which the page of its TIC announces. When it turns out to be a false positive, it stays hidden for as long as it has that date.

### Linking EBs that show the same signal

TESS has large pixels, so the eclipses of an EB can show up in the light curves of its neighbors too. The EBs with the same signal are linked to one `SharedSignal`, whether or not it is known which star the signal comes from. Curators can do that on the triage page of the TIC, which compares its light curve with those of its neighbors, or via the script:
```python
>>> from catalog.models import EB, TIC
>>> eb = EB.objects.get(tic__tess_id=237117591, signal_id=1)
>>> neighbor = eb.counterpart(TIC.objects.get(tess_id=237117602))
>>> eb.link(neighbor)
```
`counterpart()` gives the EB of the other star that has this signal. A star that does not have it yet gets it: as a candidate, or staged if `eb` is not public yet.

Once it is known where the signal comes from, `set_as_origin()` confirms that EB and makes false positives of all others that are linked to it. The reason goes into the disposition log of each, with its credit:
```python
>>> neighbor.set_as_origin('Gaia only sees the eclipses on this star.', attribution='A. Colleague, Some University', reference='priv. comm.')
```
An EB that is linked to it later becomes a false positive right away. To correct a wrong origin, set another EB as the origin. `eb.unlink()` undoes a link; an EB that was only added by linking is deleted then.

### Creating or updating static files

As mentioned above, the class method `from_mast()` can optionally generate all static files (when `create_static=True` is passed). There is also a dedicated method to generate static files:
```python
>>> from catalog.models import TIC
>>> tic = TIC.objects.filter(tess_id=123456789)[0]
>>> tic.create_static_files(static_dir='static/catalog')
```
The plots are stored in `plots/<provenance>/<last three digits of the TESS ID>` under `static_dir`, such as `plots/QLP/789/tic0123456789.QLP.lc.png`; `backend.plot_path()` gives the path of any plot.

The arguments to `create_static_files()` are listed in the table below.

| Argument | Type | Default | Description |
|----------|------|---------|-------------|
| `static_dir` | string | 'static/catalog' | base directory to store the static files in |
| `data_dir` | string | 'static/catalog' | base directory with cached fits files |
| `filelist` | list | None | an optional cached list of fits files (output of `glob(*.fits`) |
| `export_lc` | boolean | True | should data files be exported to an ascii file |
| `export_spd` | boolean | True | should a power spectrum be computed and exported to an ascii file |
| `plot_lc` | boolean | True | should all LC-related plots (lc, zlc, ph) be plotted |
| `plot_spd` | boolean | True | should a power spectrum plot be plotted |
| `force_overwrite` | boolean | False | should existing data/plots be overwritten |
