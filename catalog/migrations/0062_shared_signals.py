import django.db.models.deletion
from django.db import migrations, models


class Migration(migrations.Migration):
    """
    Links the EBs that show the same signal. Apply it before the new code is running;
    the code before it works on the migrated database too.
    """

    dependencies = [
        ('catalog', '0061_remove_in_catalog_and_staged'),
    ]

    operations = [
        migrations.AddField(
            model_name='eb',
            name='added_by_link',
            field=models.BooleanField(db_default=False, default=False, editable=False, verbose_name='added by linking'),
        ),
        migrations.CreateModel(
            name='SharedSignal',
            fields=[
                ('id', models.AutoField(auto_created=True, primary_key=True, serialize=False, verbose_name='ID')),
                ('true_source', models.OneToOneField(blank=True, null=True, on_delete=django.db.models.deletion.PROTECT, related_name='source_of', to='catalog.eb')),
            ],
        ),
        migrations.AddField(
            model_name='eb',
            name='shared_signal',
            field=models.ForeignKey(blank=True, null=True, on_delete=django.db.models.deletion.SET_NULL, related_name='ebs', to='catalog.sharedsignal'),
        ),
    ]
