"""
What the triage page shows and does (see views.ApiTriageView and triage.js).

state() describes the signals of a TIC and of the stars around it, and change() does what
the buttons of the page ask for: it links stars that show the same signal, sets where the
signal comes from, and changes dispositions and ephemerides. The models have the rules for
that (see models.SharedSignal); the page only shows what they make of it.
"""

import logging

import numpy as np
from astropy.coordinates import SkyCoord
from django.db import transaction
from django.db.models import Max, Q
from django.utils.dateparse import parse_date

from . import backend
from .models import EB, TIC, Disposition, DispositionEntry, Ephemeris
from .provenances import by_preference, get_provenance

logger = logging.getLogger(__name__)

RADIUS = 300  # how far from the TIC to look for other stars, in arcsec

COMPASS = ('N', 'NNE', 'NE', 'ENE', 'E', 'ESE', 'SE', 'SSE', 'S', 'SSW', 'SW', 'WSW', 'W', 'WNW', 'NW', 'NNW')


def brightness(tic, Tmag):
    """How bright a star with this `Tmag` is, relative to the TIC; None if either magnitude is not known."""
    return None if None in (Tmag, tic.Tmag) else 10 ** (-0.4 * (Tmag - tic.Tmag))


def relate(tic, stars):
    """
    Adds to each of `stars`, which are dicts with an `ra`, a `dec` and a `Tmag`, how it
    relates to the TIC; what is not known is None:

    * `separation`, in arcsec, and `direction`: where it is, seen from the TIC;
    * `dilution`: how many times deeper its eclipses have to be than those that are seen on
      the TIC, if they are its own, and the TIC only shows them because all of its light is
      in the same aperture. If only a part of it is in there, they have to be deeper still.
      It is one number for depths that are fractions of the light of both stars, `shared`,
      and another for fractions of the light of the TIC alone, `own` (see
      Provenance.own_brightness).
    """
    for star in stars:
        relative = brightness(tic, star['Tmag'])
        star['dilution'] = None if relative is None else {'shared': 1 + 1 / relative, 'own': 1 / relative}

    placed = [star for star in stars if None not in (star['ra'], star['dec'], tic.ra, tic.dec)]
    for star in stars:
        star['separation'] = star['direction'] = None
    if placed:
        center = SkyCoord(tic.ra, tic.dec, unit='deg')
        positions = SkyCoord([star['ra'] for star in placed], [star['dec'] for star in placed], unit='deg')
        separations, angles = center.separation(positions).arcsec, center.position_angle(positions).deg
        for star, separation, angle in zip(placed, separations, angles):
            star['separation'] = float(separation)
            star['direction'] = COMPASS[round(angle / 22.5) % 16]
    return stars


def neighborhood(tic):
    """The other TICs in the database that are within RADIUS of the TIC, or linked to one of its signals."""
    nearby = TIC.objects.none()
    if None not in (tic.ra, tic.dec):
        margin = RADIUS / 3600
        nearby = TIC.objects.filter(dec__range=(tic.dec - margin, tic.dec + margin))
        if abs(tic.dec) + margin < 89:
            margin /= np.cos(np.radians(abs(tic.dec) + margin))
            west, east = (tic.ra - margin) % 360, (tic.ra + margin) % 360
            nearby = nearby.filter(ra__range=(west, east)) if west < east else nearby.filter(Q(ra__gte=west) | Q(ra__lte=east))
    signals = EB.objects.filter(tic=tic).exclude(shared_signal=None).values_list('shared_signal', flat=True)
    linked = set(EB.objects.filter(shared_signal__in=list(signals)).values_list('tic', flat=True))

    stars = TIC.objects.filter(Q(pk__in=list(nearby.values_list('pk', flat=True))) | Q(pk__in=linked)).exclude(pk=tic.pk)
    return [star for star in stars if star.pk in linked or (tic.separation(star) or 0) <= RADIUS]


def describe_ephemeris(ephemeris):
    """An ephemeris and who it is from, as text."""
    if ephemeris is None:
        return 'none'
    bjd0 = 'unknown' if ephemeris.bjd0 is None else f'{ephemeris.bjd0:.6f}'
    period = 'unknown' if ephemeris.period is None else f'{ephemeris.period:.6f}'
    return f'{bjd0} + E \N{MULTIPLICATION SIGN} {period} ({ephemeris.source})'


def state(tic):
    """
    The TIC and the stars around it that are in the database, as a dict for JSON: the
    `stars`, of which the first one is the TIC itself, each with its signals, ephemerides
    and syndicated provenances. Stars show the same signal if their signals have the same
    `group`; one of these can be its `origin`, and then the group is `settled`. For those
    that are not linked, each ephemeris has the signals that are like it, as the primary
    keys of their EBs: at most one of each star with the `same_period`, as EB.counterpart()
    finds it, and which of these have the `same_epoch` too. `used_by` are the EBs that have
    this bjd0 and period.
    """
    stars = [tic, *neighborhood(tic)]
    ebs = EB.objects.filter(tic__in=stars).select_related('shared_signal', 'ephemeris').prefetch_related('origin').order_by('signal_id')
    ephemerides = Ephemeris.objects.filter(tic__in=stars).select_related('source').order_by('pk')
    ebs_of = {star.pk: [eb for eb in ebs if eb.tic_id == star.pk] for star in stars}

    def similar(ephemeris):
        same = [eb for eb in map(ephemeris.with_same_period, ebs_of.values()) if eb is not None]
        return {'same_period': [eb.pk for eb in same], 'same_epoch': [eb.pk for eb in same if ephemeris.has_same_epoch(eb.ephemeris)]}

    return {'stars': relate(tic, [{
        'tess_id': star.tess_id,
        'ra': star.ra,
        'dec': star.dec,
        'Tmag': star.Tmag,
        'provenances': by_preference(backend.syndicated_provenances(star.tess_id)),
        'signals': [{
            'eb': eb.pk,
            'signal': eb.signal_id,
            'ephemeris': eb.ephemeris_id,
            'disposition': eb.disposition,
            'label': eb.get_disposition_display(),
            'release_date': eb.release_date and eb.release_date.isoformat(),
            'group': eb.shared_signal_id,
            'settled': eb.shared_signal is not None and eb.shared_signal.true_source_id is not None,
            'origin': eb.shared_signal is not None and eb.shared_signal.true_source_id == eb.pk,
            'contributed_by': [origin.name for origin in eb.origin.all()],
        } for eb in ebs_of[star.pk]],
        'ephemerides': [{
            'id': ephemeris.pk,
            'bjd0': ephemeris.bjd0,
            'period': ephemeris.period,
            'text': describe_ephemeris(ephemeris),
            'used_by': [eb.pk for eb in ebs if eb.ephemeris and (eb.ephemeris.bjd0, eb.ephemeris.period) == (ephemeris.bjd0, ephemeris.period)],
            **similar(ephemeris),
        } for ephemeris in ephemerides if ephemeris.tic_id == star.pk and ephemeris.period],
    } for star in stars])}


def depths(tic, provenance, bjd0, period, start=None, end=None):
    """
    The eclipse depths of the TIC and of the stars around it (see backend.eclipse_depth()).

    An ephemeris that is a little off smears the eclipses out over the years, so that they
    seem to be much shallower than they are, but near its bjd0 they still line up. If that
    is the case for the TIC, the depths are measured in these times only.

    A depth is a fraction of the light of the star itself, so a faint star can have the
    deepest eclipses without being where they come from: it only takes a little light of a
    brighter one. The light that is lost, in units of the light of the TIC, can be compared
    between the stars; it is the most on the star that the eclipses come from.

    Some provenances have no light curve of the TIC, or hardly show its eclipses. How bright
    another star has to be to cause the signal does not depend on that, so then it follows from
    the depth in the provenance that shows the eclipses best.

    Returns
    -------
    dict
        The `depths` by TESS ID, for the stars that have a light curve of the provenance;
        the `light_lost` by TESS ID, for those whose brightness is known, which is empty if
        the provenance has fluxes from which it does not follow (see
        Provenance.own_brightness); `lined_up`, the start and end of the times near bjd0 if
        that is where the depths are from, otherwise None; and `signal_depth`, the depth on
        the TIC that the other stars have to explain, with the `signal_provenance` that it is
        from, which are None if no provenance shows the eclipses, and which `dilution` goes
        with it (see relate()).
    """
    def measure(star, *times, name=provenance):
        try:
            return backend.eclipse_depth(star.tess_id, name, bjd0, period, *times)
        except (FileNotFoundError, KeyError, ValueError):  # it has no such light curve
            return None, None

    def is_seen(depth, uncertainty):
        return depth is not None and depth > 5 * uncertainty

    times, lined_up = (start, end), None
    margin = max(14, min(10 * period, 100))  # days
    near = (bjd0 - margin, bjd0 + margin)
    own, (nearby, uncertainty) = measure(tic, *times), measure(tic, *near)
    if None not in (own[0], nearby) and nearby - 5 * uncertainty > max(0.001, 2 * own[0]):
        times = lined_up = near
        own = nearby, uncertainty

    signal_depth, signal_provenance = (own[0], provenance) if is_seen(*own) else (None, None)
    everywhere = [(name, *measure(tic, *window, name=name)) for name in backend.syndicated_provenances(tic.tess_id) for window in ((), near)]
    clearest = max((found for found in everywhere if is_seen(*found[1:])), key=lambda found: found[1] / max(found[2], 1e-6), default=None)
    if clearest and (signal_depth is None or signal_depth < clearest[1] / 2):
        signal_provenance, signal_depth, _ = clearest

    measured = [(star, measure(star, *times)[0]) for star in [tic, *neighborhood(tic)]]
    measured = [(star, depth, brightness(tic, star.Tmag)) for star, depth in measured if depth is not None]
    return {
        'depths': {star.tess_id: depth for star, depth, _ in measured},
        'light_lost': {
            star.tess_id: depth * relative for star, depth, relative in measured if relative is not None
        } if measured and get_provenance(provenance).own_brightness else {},
        'lined_up': lined_up,
        'signal_depth': signal_depth,
        'signal_provenance': signal_provenance,
        'dilution': 'own' if signal_provenance and get_provenance(signal_provenance).own_brightness else 'shared',
    }


# The changes. Each of these takes the TIC, what the page sent, and the user who did it, and
# returns the EB that the signal was found to come from, if that is what the change was about.
# They raise a ValueError or a ValidationError if something is not possible.

def _get(data, name, queryset, field, missing):
    """The object of `queryset` whose `field` is what the page sent as `name`; a ValueError that says `missing` if there is none."""
    try:
        return queryset.get(**{field: int(data.get(name, ''))})
    except (ValueError, queryset.model.DoesNotExist):
        raise ValueError(missing) from None


def _signal(tic, data):
    return _get(data, 'eb', EB.objects.filter(tic=tic), 'pk', f'Select a signal of TIC {tic.tess_id}.')


def _ephemeris(data):
    """The ephemeris that is selected on the page, if there is one."""
    return _get(data, 'ephemeris', Ephemeris.objects, 'pk', 'Select an ephemeris.') if data.get('ephemeris') else None


def _counterpart(eb, tess_id, data, user):
    """The signal `eb` on another star, looked for with the ephemeris that is selected on the page."""
    star = TIC.objects.filter(tess_id=tess_id).first()
    if star is None:
        raise ValueError(f'TIC {tess_id} is not in the database yet; add it first.')
    return eb.counterpart(star, _ephemeris(data), user)


def _credit(data):
    return {name: data.get(name, '').strip() for name in ('reason', 'attribution', 'reference')}


def link(tic, data, user):
    """Links the signal to the same one on another star, which gets it if it does not have it yet."""
    eb = _signal(tic, data)
    eb.link(_counterpart(eb, data.get('star'), data, user), user)


def unlink(tic, data, user):
    """Takes a star, which can be the TIC itself, out of a signal that it shares with the TIC."""
    shared = EB.objects.filter(shared_signal__in=EB.objects.filter(tic=tic).exclude(shared_signal=None).values('shared_signal'))
    _get(data, 'eb', shared, 'pk', 'These stars are not linked anymore.').unlink(user)


def set_origin(tic, data, user):
    """
    Sets the star that the signal comes from, and links it and the stars in `also` to the
    signal of the TIC. All of them get the ephemeris that is selected on the page.
    """
    eb = _signal(tic, data)
    on = {tess_id: _counterpart(eb, tess_id, data, user) for tess_id in [data.get('star'), *data.getlist('also')] if tess_id != str(tic.tess_id)}
    on[str(tic.tess_id)] = eb
    source = on.pop(data.get('star'))
    ephemeris = _ephemeris(data)
    if ephemeris is not None:
        source.with_linked().use_ephemeris(ephemeris, user)
    source.set_as_origin(shown_on=list(on.values()), user=user, **_credit(data))
    return source


def set_disposition(tic, data, user):
    """Adds an entry to the disposition log of a signal, and sets its tentative release date."""
    eb = _signal(tic, data)
    disposition = data.get('disposition', '')
    date = data.get('release_date', '')
    release_date = parse_date(date)  # None if it does not look like a date, ValueError if there is no such day
    if date and release_date is None:
        raise ValueError('The release date must be given as YYYY-MM-DD.')
    # the date goes when the EB becomes public, as a candidate or in the catalog:
    if disposition not in (Disposition.STAGED, Disposition.FALSE_POSITIVE):
        release_date = None

    DispositionEntry.add(eb, disposition, user=user, **_credit(data))
    if release_date != eb.release_date:
        eb.add_history(f'changed in triage: release_date: {eb.release_date} -> {release_date}', username=user.get_username())
        eb.release_date = release_date
        eb.save(update_fields=['release_date', 'date_modified'])


def set_ephemeris(tic, data, user):
    """Gives a signal, on the TIC and on the stars that are linked to it, another one of their ephemerides."""
    ebs = _signal(tic, data).with_linked()
    ephemerides = Ephemeris.objects.filter(tic__in=ebs.values('tic'))
    ebs.use_ephemeris(_get(data, 'ephemeris', ephemerides, 'pk', f'Select an ephemeris of TIC {tic.tess_id}, or of a star that is linked to it.'), user)


ACTIONS = {
    'link': link,
    'unlink': unlink,
    'origin': set_origin,
    'disposition': set_disposition,
    'ephemeris': set_ephemeris,
}


def _involved(tess_ids):
    """The EBs of the stars, and those that they are linked to, by primary key."""
    ebs = EB.objects.filter(tic__tess_id__in=tess_ids)
    signals = list(ebs.exclude(shared_signal=None).values_list('shared_signal', flat=True))
    return EB.objects.filter(Q(pk__in=list(ebs.values_list('pk', flat=True))) | Q(shared_signal__in=signals)).select_related(
        'tic', 'shared_signal', 'ephemeris__source',
    ).in_bulk()


def _describe(old, new, logged):
    """What became of an EB, as text; None if nothing did."""
    if new is None:
        return 'removed again, as only the link had added it'

    def is_origin(eb):
        return eb is not None and eb.shared_signal is not None and eb.shared_signal.true_source_id == eb.pk

    texts = []
    if old is None:
        texts += [f'added with the ephemeris {describe_ephemeris(new.ephemeris)}', new.get_disposition_display()]
    else:
        if old.disposition != new.disposition:
            texts.append(f'{old.get_disposition_display()} \N{RIGHTWARDS ARROW} {new.get_disposition_display()}')
        elif logged:
            texts.append(f'stays {new.get_disposition_display()}')
        if old.ephemeris_id != new.ephemeris_id:
            texts.append(f'ephemeris: {describe_ephemeris(old.ephemeris)} \N{RIGHTWARDS ARROW} {describe_ephemeris(new.ephemeris)}')
        if old.shared_signal_id is None and new.shared_signal_id is not None:
            texts.append('linked')
        elif old.shared_signal_id is not None and new.shared_signal_id is None:
            texts.append('not linked anymore')
        if old.release_date != new.release_date:
            texts.append(f'release date: {old.release_date or "none"} \N{RIGHTWARDS ARROW} {new.release_date or "none"}')
    if is_origin(new) and not is_origin(old):
        texts.append('the origin of the signal')
    elif is_origin(old) and not is_origin(new):
        texts.append('not the origin anymore')
    if texts and (old is None or old.is_unreleased) and not new.is_unreleased:
        texts.append('public from now on')
    elif texts and new.is_unreleased:
        texts.append('withheld until ' + (new.release_date.isoformat() if new.release_date else 'its release'))
    return '; '.join(texts) or None


def change(tic, data, user):
    """
    Does what the page asks for, or only finds out what that would change, if `data` has a `preview`.

    Parameters
    ----------
    tic : TIC
        The star that the page is about.
    data : QueryDict
        The `action`, one of ACTIONS, and what it needs: `eb`, the primary key of the signal;
        `star`, the TESS ID of another star; `ephemeris`, the primary key of the selected one;
        `also`, the TESS IDs of other stars that show the signal; and what the disposition log
        gets: `disposition`, `reason`, `attribution`, `reference` and `release_date`.
    user : User
        Who asks for it.

    Returns
    -------
    list of dict
        What changes, or would change: the `tess_id` and the `signal` of each EB, and a `text`.

    Raises
    ------
    ValueError, ValidationError
        If that is not possible; nothing changes then.
    """
    action = ACTIONS.get(data.get('action'))
    if action is None:
        raise ValueError('There is no such action.')
    preview = 'preview' in data
    if preview:  # the page asks before there is a comment
        data = data.copy()
        data['reason'] = data['attribution'] = data['reference'] = 'preview'

    with transaction.atomic():
        TIC.objects.select_for_update().only('pk').get(pk=tic.pk)  # one change at a time
        tess_ids = {tic.tess_id, *(int(tess_id) for tess_id in (data.get('star', ''), *data.getlist('also')) if tess_id.isdecimal())}
        before = _involved(tess_ids)
        latest = DispositionEntry.objects.aggregate(Max('pk'))['pk__max'] or 0
        source = action(tic, data, user)
        after = _involved(tess_ids | {eb.tic.tess_id for eb in before.values()})
        logged = set(DispositionEntry.objects.filter(pk__gt=latest, eb__in=after).values_list('eb', flat=True))
        if preview:
            transaction.set_rollback(True)

    changes = {}
    for pk, eb in {**before, **after}.items():
        text = _describe(before.get(pk), after.get(pk), pk in logged)
        if text is not None:
            changes[pk] = {'tess_id': eb.tic.tess_id, 'signal': eb.signal_id, 'text': text}

    if source is not None and source.prim_depth_pf is None and source.prim_depth_2g is None:
        note = _measure(source, user, preview)
        if note:
            changes[source.pk]['text'] += f'; {note}'
    return sorted(changes.values(), key=lambda change: (change['tess_id'] != tic.tess_id, change['tess_id'], change['signal']))


def _measure(eb, user, preview):
    """Fits the eclipse depths and widths of an EB that does not have them, on its own light curve, and says so."""
    if not backend.syndicated_provenances(eb.tic.tess_id):
        return 'its eclipse depths and widths stay empty, as it has no light curves yet'
    if not preview:
        try:
            eb.fit_geometry(username=user.get_username())
        except Exception as error:  # the signal has its origin, with or without them
            logger.exception('The eclipses of %s could not be measured', eb)
            return f'its eclipse depths and widths could not be measured ({error})'
    return 'its eclipse depths and widths are measured on its own light curve'
