from datetime import date

from django.db import migrations

# the first entries of the news page: the updates since 1.0, dated by when each went
# live, oldest first, so that entries of the same day are shown newest first (see
# News.Meta.ordering). Later news is posted in the admin.
NEWS = [
    (date(2026, 12, 5),
     'Version 1.0: the catalog now runs on an up-to-date software stack, and every change to an EB is recorded '
     'in a history table on its page.'),
    (date(2026, 12, 9),
     'Version 1.1: the ephemerides page shows the periodogram of the selected light curve and switches it along '
     'with the provenance, data thinning applies to the selected light curve, and dragging across the periodogram '
     'sets the period. Searching by sector, number of sectors and signal ID works again and covers every sector, '
     'quick search finds zero-padded TIC IDs, and links to a TIC\'s second and later signals (such as '
     '/0000091961.02) show the right signal. TIC metadata from MAST and SIMBAD is refreshed more reliably and now '
     'includes Gaia DR3 IDs. The CSV export labels the Galactic coordinates correctly and includes the date each '
     'entry was last modified.'),
    (date(2026, 12, 14),
     'Version 1.1.2 makes the ephemerides page easier to use: dragging across the phase plot shifts t0 and '
     'dragging across the periodogram sets the period, each with its own toolbar tool; the selected tool is '
     'highlighted and every tool has a tooltip; and the Half and Double period buttons pan a zoomed-in '
     'periodogram to the new period. Computing the Lomb-Scargle periodogram of a long light curve no longer '
     'runs the server out of memory.'),
    (date(2026, 12, 14),
     'Versions 1.1.3 and 1.1.4 fix the syndicated light curves: many older files held a one-row placeholder '
     'instead of their SPOC light curve (occasionally TGLC, CDIPS or QLP), which could break the ephemerides '
     'page. Syndicating a TIC now finds placeholder and missing light curves and downloads only those, and also '
     'makes the TIC\'s light curve, phase and periodogram plots. Light curves that MAST has no data for are left '
     'out of the ephemerides page.'),
    (date(2026, 12, 15),
     'Version 1.1.5 adds the HALO-TESS and TESS-YSO light curves. On the ephemerides page, the phase plot shows '
     'only the points within the light curve plot\'s time range, so zooming in on part of the light curve '
     'phases that part alone. TICs whose MAST entry lacks a field, such as the metallicity, can now be added and '
     'refreshed.'),
    (date(2026, 12, 15),
     'Sector 1751 is now in the sector table: the special TESS pointing at the interstellar comet 3I/ATLAS, '
     'from 2026-01-15 to 2026-01-22, which paused sector 99. TICs observed then are linked to it the next time '
     'their metadata is refreshed. Details: https://heasarc.gsfc.nasa.gov/docs/tess/sector1751_summary.html'),
    (date(2026, 12, 15),
     'TESS EB portal upgraded to 1.2. Latest data and provenances have been syndicated. For curators, '
     'syndicating a TIC and refreshing its metadata now run in the background, with a dialog that shows '
     'their progress.'),
]


def seed(apps, schema_editor):
    News = apps.get_model('catalog', 'News')
    News.objects.bulk_create([News(date=day, text=text) for day, text in NEWS])


def unseed(apps, schema_editor):
    News = apps.get_model('catalog', 'News')
    for day, text in NEWS:
        News.objects.filter(date=day, text=text).delete()


class Migration(migrations.Migration):

    dependencies = [
        ('catalog', '0055_news'),
    ]

    operations = [
        migrations.RunPython(seed, unseed),
    ]
