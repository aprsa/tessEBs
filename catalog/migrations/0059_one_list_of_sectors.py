import catalog.models
from django.db import migrations, models


def add_to_tics(apps, schema_editor):
    """Adds the sectors that only an EB lists to its TIC, so that none are lost with the EB's list."""
    EB = apps.get_model('catalog', 'EB')
    Listed = apps.get_model('catalog', 'TIC').sectors.through
    of_tic = Listed.objects.filter(tic_id=models.OuterRef('eb__tic_id'), sector_id=models.OuterRef('sector_id'))
    missing = EB.sectors.through.objects.filter(~models.Exists(of_tic)).values_list('eb__tic_id', 'sector_id').distinct()
    Listed.objects.bulk_create(Listed(tic_id=tic_id, sector_id=sector_id) for tic_id, sector_id in list(missing))


class Migration(migrations.Migration):
    """
    The sectors are listed with the TIC only, instead of with the TIC and each of its EBs.

    Apply it after the new code is running: the code before it still uses the EBs' lists.
    """

    dependencies = [
        ('catalog', '0058_eb_staged'),
    ]

    operations = [
        migrations.RunPython(add_to_tics, migrations.RunPython.noop),
        migrations.RemoveField(
            model_name='eb',
            name='sectors',
        ),
        migrations.AlterField(
            model_name='ephemeris',
            name='period',
            field=models.FloatField(blank=True, null=True, validators=[catalog.models.validate_period], verbose_name='orbital period'),
        ),
    ]
