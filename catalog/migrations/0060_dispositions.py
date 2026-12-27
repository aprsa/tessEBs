import catalog.models
import django.db.models.deletion
from django.conf import settings
from django.db import migrations, models

DISPOSITIONS = [('candidate', 'candidate'), ('staged', 'staged'), ('confirmed', 'confirmed'), ('false_positive', 'false positive')]


def fill_dispositions(apps, schema_editor):
    """The EBs in the catalog are confirmed, and the staged ones staged; the others are candidates."""
    ebs = apps.get_model('catalog', 'EB').objects
    ebs.filter(in_catalog=True).update(disposition='confirmed')
    ebs.filter(staged=True).update(disposition='staged')


class Migration(migrations.Migration):
    """
    Dispositions, and their log, take the place of the in_catalog and staged fields.

    Those fields stay until the next migration, so that the code before this one keeps
    working on the migrated database; in_catalog gets a default, so that the new code,
    which leaves it out, can add EBs until then.
    """

    dependencies = [
        migrations.swappable_dependency(settings.AUTH_USER_MODEL),
        ('catalog', '0059_one_list_of_sectors'),
    ]

    operations = [
        migrations.AddField(
            model_name='eb',
            name='disposition',
            field=models.CharField(choices=DISPOSITIONS, db_default='candidate', default='candidate', max_length=16, verbose_name='disposition'),
        ),
        migrations.AlterField(
            model_name='eb',
            name='release_date',
            field=models.DateField(blank=True, help_text='When a staged EB is expected to become public; its page says so. A false positive with a date is withheld from visitors too.', null=True, verbose_name='tentative release date'),
        ),
        migrations.AlterField(
            model_name='eb',
            name='in_catalog',
            field=models.BooleanField(db_default=False, default=False, verbose_name='in catalog'),
        ),
        migrations.CreateModel(
            name='DispositionEntry',
            fields=[
                ('id', models.AutoField(auto_created=True, primary_key=True, serialize=False, verbose_name='ID')),
                ('disposition', models.CharField(choices=DISPOSITIONS, max_length=16, verbose_name='disposition')),
                ('reason', models.TextField(help_text='Why: what was looked at, and what it showed. Public.', validators=[catalog.models.validate_no_email], verbose_name='comment')),
                ('attribution', models.CharField(blank=True, help_text='Who found it: a name, and an affiliation. Public.', max_length=200, validators=[catalog.models.validate_no_email], verbose_name='attribution')),
                ('reference', models.CharField(blank=True, help_text='Where it is from: a paper, or "priv. comm.". Public.', max_length=200, validators=[catalog.models.validate_no_email], verbose_name='reference')),
                ('date_added', models.DateTimeField(auto_now_add=True, verbose_name='date added')),
                ('eb', models.ForeignKey(on_delete=django.db.models.deletion.CASCADE, related_name='disposition_log', to='catalog.eb')),
                ('user', models.ForeignKey(blank=True, null=True, on_delete=django.db.models.deletion.SET_NULL, related_name='+', to=settings.AUTH_USER_MODEL)),
            ],
            options={
                'verbose_name': 'disposition log entry',
                'verbose_name_plural': 'disposition log entries',
                'ordering': ['-pk'],
            },
        ),
        migrations.RunPython(fill_dispositions, migrations.RunPython.noop),
        migrations.AddIndex(
            model_name='eb',
            index=models.Index(fields=['disposition'], name='eb_disposition'),
        ),
    ]
