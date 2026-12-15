from datetime import date

from django.db import migrations

# the first entries of the news page, as edited for the 1.2 release (and as posted on
# terra), dated by when each went live, oldest first, so that entries of the same day
# are shown newest first (see News.Meta.ordering). Later news is posted in the admin.
NEWS = [
    (date(2026, 12, 5),
     'Version 1.0: the catalog now runs on an up-to-date software stack, and every change to an EB is recorded '
     'in a history table on its page.'),
    (date(2026, 12, 14),
     'Light curves that MAST has no data for are left out of the ephemerides page.'),
    (date(2026, 12, 15),
     'Two new provenances added: HALO-TESS and TESS-YSO.'),
    (date(2026, 12, 15),
     'Sector 1751 added to the sector table. This is a special TESS pointing at the interstellar comet 3I/ATLAS, '
     'from 2026-01-15 to 2026-01-22, during sector 99. '
     'Details: https://heasarc.gsfc.nasa.gov/docs/tess/sector1751_summary.html'),
    (date(2026, 12, 15),
     'TESS EB portal upgraded to 1.2. Latest data and provenances have been syndicated.'),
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
