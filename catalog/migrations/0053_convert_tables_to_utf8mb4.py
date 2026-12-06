"""
Converts every table, and the database default, to utf8mb4.

Most tables were created long ago as latin1, which MariaDB treats as
Windows-1252: it holds names like "Prša", but rejects "Čokić", "Łukasz",
Greek letters or symbols with "Incorrect string value". A few later tables
use the older utf8mb4_general_ci collation. After this migration every table
uses utf8mb4 with the server's current default collation.

The migration only touches tables whose collation differs, so on databases
created on MariaDB 11.6 or later it does nothing, and it skips other database
backends (such as SQLite in tests).
"""

from django.db import migrations

CHARSET = 'utf8mb4'


def collation_for(connection):
    # the default utf8mb4 collation of current servers:
    return 'utf8mb4_uca1400_ai_ci' if connection.mysql_is_mariadb else 'utf8mb4_0900_ai_ci'


def convert_to_utf8mb4(apps, schema_editor):
    connection = schema_editor.connection
    if connection.vendor != 'mysql':
        return

    collation = collation_for(connection)
    quote = schema_editor.quote_name
    with connection.cursor() as cursor:
        cursor.execute(
            "SELECT TABLE_NAME FROM information_schema.TABLES "
            "WHERE TABLE_SCHEMA = DATABASE() AND TABLE_TYPE = 'BASE TABLE' AND TABLE_COLLATION <> %s",
            [collation],
        )
        tables = [row[0] for row in cursor.fetchall()]

        # foreign keys between tables that are not yet converted would
        # otherwise object to columns of different character sets:
        cursor.execute('SET FOREIGN_KEY_CHECKS = 0')
        try:
            for table in tables:
                cursor.execute(f'ALTER TABLE {quote(table)} CONVERT TO CHARACTER SET {CHARSET} COLLATE {collation}')
        finally:
            cursor.execute('SET FOREIGN_KEY_CHECKS = 1')

        # tables created by future migrations inherit the database default:
        cursor.execute(
            'SELECT DEFAULT_COLLATION_NAME FROM information_schema.SCHEMATA WHERE SCHEMA_NAME = DATABASE()'
        )
        if cursor.fetchone()[0] != collation:
            cursor.execute(f'ALTER DATABASE {quote(connection.settings_dict["NAME"])} CHARACTER SET {CHARSET} COLLATE {collation}')


class Migration(migrations.Migration):

    # ALTER TABLE commits implicitly on MariaDB, so a transaction around it means nothing:
    atomic = False

    dependencies = [
        ('catalog', '0052_eb_ephemeris_shared'),
    ]

    # Reversing does nothing: converting back to latin1 would fail on, or
    # mangle, any text saved since that latin1 cannot hold, and utf8mb4 works
    # with the earlier code as well.
    operations = [
        migrations.RunPython(convert_to_utf8mb4, migrations.RunPython.noop),
    ]
