from django.db import migrations, models


def restore_flags(apps, schema_editor):
    """
    Fills in_catalog and staged from the dispositions, for going back to the code before them.
    A false positive that has not been released was staged, and is staged again: that code
    would show it to everyone otherwise.
    """
    ebs = apps.get_model('catalog', 'EB').objects
    ebs.filter(disposition='confirmed').update(in_catalog=True)
    ebs.filter(models.Q(disposition='staged') | models.Q(disposition='false_positive', release_date__isnull=False)).update(staged=True)


class Migration(migrations.Migration):
    """
    Removes the fields that the dispositions replace.

    Apply it after the new code is running: the code before it still uses them.
    """

    dependencies = [
        ('catalog', '0060_dispositions'),
    ]

    operations = [
        migrations.RunPython(migrations.RunPython.noop, restore_flags),
        migrations.RemoveConstraint(
            model_name='eb',
            name='eb_staged_not_in_catalog',
        ),
        migrations.RemoveField(
            model_name='eb',
            name='in_catalog',
        ),
        migrations.RemoveField(
            model_name='eb',
            name='staged',
        ),
    ]
