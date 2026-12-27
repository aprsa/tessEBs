import os
import re
import csv
import json
import math

import numpy as np
from django.conf import settings
from django.shortcuts import render, redirect, get_object_or_404
from django.http import FileResponse, HttpResponse, JsonResponse
from django.core.exceptions import BadRequest, ValidationError
from django.utils.decorators import method_decorator
from django.contrib.auth.decorators import login_required
from django.contrib.auth.mixins import LoginRequiredMixin
from django.core.paginator import Paginator
from django.db import transaction
from django.db.models import Count, Exists, Max, Min, OuterRef, Subquery
from django.db.models.functions import Coalesce
from django.contrib import messages
from django.contrib.auth import logout
from django.urls import reverse, reverse_lazy
from django.utils import timezone
from django.utils.http import url_has_allowed_host_and_scheme

from csv_export.views import CSVExportView

from django.views.generic import View, TemplateView, ListView
from django.views.generic.detail import BaseDetailView
from django.contrib.auth.views import LogoutView, PasswordChangeView, PasswordResetView
from django.contrib.auth.forms import PasswordChangeForm, PasswordResetForm

from . import backend
from . import jobs
from . import pipeline as pl
from . import triage
from .ephemeris_ui import OPACITIES, NoLightCurveData, create_ephemeris_ui
from .lightcurve_ui import create_comparison_ui, create_lightcurve_ui
from .models import EB, TIC, Disposition, Ephemeris, EphemerisSource, Job, News, Sector
from .provenances import by_preference, get_provenance, supported_provenances


class MainView(ListView):
    template_name = 'catalog/mainlist.html'

    def __init__(self):
        EBs = EB.objects.filter(disposition=Disposition.CONFIRMED).order_by('tic__tess_id').with_related('sectors')
        self.paginator = Paginator(EBs, 100)

    def get_context_data(self, **kwargs):
        context = super().get_context_data(**kwargs)
        context['link'] = '?order_by=tic'
        context['ebno'] = self.paginator.count
        context['page_of_EBs'] = self.paginator.get_page(self.page_num)
        context['fields'] = ['tic__tess_id', 'sectors', 'morph_coeff', 'source', 'flags']
        return context

    def get_queryset(self):
        self.page_num = self.request.GET.get('page', 1)


class DetailsView(TemplateView):
    # Yes, it would be tempting to have this subclassed from DetailView, but that isn't easy.
    # The problem is that we don't use pk as an identifier and it gets messier than simply
    # using the TemplateView.

    model = EB
    template_name = 'catalog/details.html'

    def get_context_data(self, **kwargs):
        context = super().get_context_data(**kwargs)
        tess_id = context.get('tess_id', None)

        try:
            tic = TIC.objects.get(tess_id=tess_id)
        except TIC.DoesNotExist:
            tic = None

        context['tic'] = tic

        ebs = EB.objects.visible_to(self.request.user).filter(tic__tess_id=tess_id).order_by('signal_id')

        # visitors only get to know that an EB is not public yet, and until when; that goes for
        # a TIC that has no other EBs, and for an address that asks for a signal that is withheld:
        withheld = EB.objects.withheld_from(self.request.user).filter(tic__tess_id=tess_id)
        if ebs.exists():
            withheld = withheld.filter(signal_id=context.get('signal_id'))
        if withheld.exists():
            context['withheld'] = True
            context['release_date'] = withheld.filter(release_date__gte=timezone.localdate()).aggregate(Min('release_date'))['release_date__min']
            return context

        # signals outside the catalog are hidden next to one that is in it, unless the
        # address asks for all signals, or for one of those:
        shown = ebs.shown()
        hidden = ebs.exclude(pk__in=shown.values_list('pk', flat=True).order_by())
        if self.request.GET.get('signals') == 'all' or hidden.filter(signal_id=context.get('signal_id')).exists():
            shown, hidden = ebs, ebs.none()
        # each signal's row opens its history; the disposition log is a table of its own:
        shown = shown.select_related('shared_signal').prefetch_related('history', 'disposition_log__user')
        context['list_of_ebs'] = shown
        context['hidden_ebs'] = hidden

        # the other stars with the same signals, and which of them the signals come from, as
        # far as visitors may know (true_source is None for a star that is not public yet):
        linked = EB.objects.visible_to(self.request.user).filter(
            shared_signal__in=[eb.shared_signal_id for eb in shown if eb.shared_signal_id]
        ).select_related('tic', 'shared_signal').order_by('tic__tess_id')
        for eb in shown:
            eb.same_signal = [other for other in linked if other.shared_signal_id == eb.shared_signal_id and other.pk != eb.pk]
            eb.true_source = next((other for other in eb.same_signal if other.pk == other.shared_signal.true_source_id), None)
            eb.true_source_separation = tic.separation(eb.true_source.tic) if eb.true_source else None
        context['any_linked'] = any(eb.same_signal for eb in shown)

        # the plots are of the first signal shown, unless the address names one:
        signal_id = context.setdefault('signal_id', shown[0].signal_id if shown else 1)

        # jobs still running for this TIC, for the page to show their progress (see jobs.js):
        context['running_jobs'] = [
            jobs.status(job) for job in Job.objects.running().filter(tess_id=tess_id)
        ] if self.request.user.is_authenticated else []

        if tic is not None:
            # check if the syndicated fits file exists:
            fits_file = os.path.join(settings.BASE_DIR, 'static', 'catalog', 'lc_data', f'tic{tess_id:010d}.fits')
            context['data_exist'] = os.path.exists(fits_file)
        else:
            context['data_exist'] = False

        # the plots are of the provenance that the address names, or else of the first one that has data:
        context['provenances'] = by_preference(backend.syndicated_provenances(tess_id)) if tic is not None else []
        provenance_name = context.setdefault('provenance_name', context['provenances'][0] if context['provenances'] else None)

        if provenance_name in context['provenances']:
            context['bokeh_script'], context['plots'] = create_lightcurve_ui()
            eb = next((eb for eb in shown if eb.signal_id == signal_id), None)
            ephemeris = eb.ephemeris if eb is not None else None
            # what lightcurves.js fills the plots with:
            context['lightcurves'] = {
                'lightcurve_url': reverse('lightcurve', kwargs={'tess_id': tess_id, 'provenance': 'PROVENANCE'}),
                'periodogram_url': reverse('periodogram', kwargs={'tess_id': tess_id, 'provenance': 'PROVENANCE'}),
                'page_url': f'/{tess_id:010d}.PROVENANCE.{signal_id:02d}',
                'signal': signal_id,
                'bjd0': (ephemeris.bjd0 or 0.0) if ephemeris is not None else None,
                'period': ephemeris.period if ephemeris is not None else None,
                'opacities': OPACITIES,
            }

        return context


class NewsView(ListView):
    """The published news entries, newest first; they're posted in the admin."""
    template_name = 'catalog/news.html'
    context_object_name = 'news'
    queryset = News.objects.filter(published=True)


class SupportPDF(BaseDetailView):
    def get_context_data(self, **kwargs):
        context = {}
        return context

    def get(self, request, *args, **kwargs):
        context = self.get_context_data()
        response = FileResponse(open('static/support.pdf', 'rb'), content_type='application/pdf')
        response['Content-Disposition'] = "inline; filename='static/support.pdf'"
        return response


class MASTExport(CSVExportView):
    model = EB
    verbose_names = False
    specify_separator = False
    filename = 'mast_data_export.csv'
    fields = (
        'tic__tess_id',
        'signal_id',
        'date_added',
        'date_modified',
        'source',
        'tic__ra',
        'tic__dec',
        'tic__pmra',
        'tic__pmdec',
        'tic__Tmag',
        'tic__teff',
        'ephemeris__bjd0',
        'ephemeris__bjd0_uncert',
        'ephemeris__period',
        'ephemeris__period_uncert',
        'morph_coeff',
        'prim_width_pf',
        'prim_depth_pf',
        'prim_pos_pf',
        'sec_width_pf',
        'sec_depth_pf',
        'sec_pos_pf',
        'prim_width_2g',
        'prim_depth_2g',
        'prim_pos_2g',
        'sec_width_2g',
        'sec_depth_2g',
        'sec_pos_2g',
        'tic__sectors',
    )

    def get_queryset(self):
        return self.model.objects.filter(disposition=Disposition.CONFIRMED).with_related('sectors')

    def get_field_value(self, obj, field_name):
        # overloading this to strip timezone info.
        if field_name == 'date_modified' or field_name == 'date_added':
            field = obj._meta.get_field(field_name)
            val = field.value_from_object(obj)
            if val:
                val = val.replace(tzinfo=None)
            return val
        return super().get_field_value(obj, field_name)

    def get_csv_writer_fmtparams(self):
        fmtparams = super().get_csv_writer_fmtparams()
        fmtparams['dialect'] = 'unix'
        fmtparams['quoting'] = csv.QUOTE_MINIMAL
        return fmtparams


class SearchView(TemplateView):
    template_name = 'catalog/search.html'

    def get_context_data(self, **kwargs):
        context = super().get_context_data(**kwargs)
        # the sector fields go up to the latest sector in the sector table:
        context['max_sector'] = Sector.objects.aggregate(Max('sector_id'))['sector_id__max'] or ''
        # only users who are logged in find staged EBs:
        context['dispositions'] = [
            choice for choice in Disposition.choices if self.request.user.is_authenticated or choice[0] != Disposition.STAGED
        ]
        return context


class InChunks:
    """
    The rows of a queryset for a template to loop over, read in chunks: the csv of a
    search has no pages, and all of its EBs with their sectors can take a lot of memory.
    """

    def __init__(self, queryset, count):
        self.queryset = queryset
        self.count = count

    def __len__(self):
        return self.count

    def __iter__(self):
        return self.queryset.iterator(chunk_size=2000)


class SearchResultsView(ListView):
    model = EB
    template_name = 'catalog/search_results.html'

    # the fields that the search form offers to order by:
    orderings = [
        'tic__tess_id', 'ephemeris__period', 'morph_coeff', 'tic__ra', 'tic__dec', 'tic__glon', 'tic__glat',
        'tic__teff', 'tic__logg', 'tic__abun', 'tic__Tmag',
    ]

    # the fields that the search form filters on, as <field>_min and <field>_max; sectors
    # are the ones the target was observed in, as shown in the results and on its page:
    filters = [
        'tic__tess_id',
        'ephemeris__bjd0',
        'ephemeris__period',
        'morph_coeff',
        'tic__ra',
        'tic__dec',
        'tic__glon',
        'tic__glat',
        'tic__teff',
        'tic__logg',
        'tic__abun',
        'tic__Tmag',
        'tic__sectors__sector_id',
        'nsectors',
        'signal_id',
    ]

    # the columns that the search form offers, in the order that the results table and
    # the csv rows have them, so that the csv header lines up with its rows; in_catalog, which
    # the form offered before there were dispositions, stays for the addresses that ask for it:
    columns = [
        'in_catalog', 'disposition', 'tic__tess_id', 'date_added', 'date_modified', 'sectors', 'tic__provenances',
        'tic__ra', 'tic__dec', 'tic__Tmag', 'tic__glon', 'tic__glat', 'tic__pmra', 'tic__pmdec',
        'bjd0', 'bjd0_uncert', 'period', 'period_uncert', 'morph_coeff', 'tic__teff', 'tic__logg',
        'tic__abun', 'source', 'flags',
    ]

    @staticmethod
    def number(name, value):
        """The value of a numeric search field; anything but a finite number is a bad request (400)."""
        try:
            number = float(value)
        except ValueError:
            number = math.nan
        if not math.isfinite(number):
            raise BadRequest(f'{name} must be a number.')
        return number

    def filter(self):
        """The form's <field>_min and <field>_max, and disposition, as filter() arguments: a list of conditions and a dict of lookups."""
        filter_list = {}
        for field in self.filters:
            ll = self.request.GET.get(field+'_min', None)
            ul = self.request.GET.get(field+'_max', None)
            if ll is not None and ll != '':
                filter_list[f'{field}__gte'] = self.number(field+'_min', ll)
            if ul is not None and ul != '':
                filter_list[f'{field}__lte'] = self.number(field+'_max', ul)

        # any disposition, unless one is asked for; the form had a checkbox each for the EBs in the
        # catalog and the staged ones before, of which the latter overrode the former:
        disposition = self.request.GET.get('disposition')
        if disposition is None:
            if self.request.GET.get('staged_only') == 'on':
                disposition = Disposition.STAGED
            elif self.request.GET.get('incat_only') == 'on':
                disposition = Disposition.CONFIRMED
        if disposition:
            if disposition not in Disposition.values:
                raise BadRequest(f'disposition must be one of {", ".join(Disposition.values)}.')
            filter_list['disposition'] = disposition

        # observed sectors are matched with a subquery on the ids of the sectors in range;
        # joining the TIC sectors instead takes seconds and multiplies the nsectors count:
        conditions = []
        sector_range = {
            lookup.removeprefix('tic__sectors__'): filter_list.pop(lookup)
            for lookup in list(filter_list) if lookup.startswith('tic__sectors__')
        }
        if sector_range:
            sector_ids = list(Sector.objects.filter(**sector_range).values_list('id', flat=True))
            conditions.append(Exists(TIC.sectors.through.objects.filter(tic_id=OuterRef('tic_id'), sector_id__in=sector_ids)))

        return conditions, filter_list

    def get_context_data(self, **kwargs):
        context = super().get_context_data(**kwargs)
        # anything but csv is html, which is paginated:
        context['format'] = 'csv' if self.request.GET.get('display_format') == 'csv' else 'html'
        context['link'] = re.sub('&page=[0-9]+', '', self.search_criteria)
        selected = self.request.GET.getlist('c')
        # if quicksearch is used, no fields will be selected; fall back:
        if not selected:
            selected = ['tic__tess_id', 'sectors', 'bjd0', 'bjd0_uncert', 'period', 'period_uncert', 'morph_coeff', 'source', 'flags']
        context['fields'] = [column for column in self.columns if column in selected]

        # what the columns show is read along with the EBs; the paginator gets it for the page it shows:
        lists = {'sectors': 'sectors', 'tic__provenances': 'provenances'}
        ebs = self.object_list.with_related(*(name for column, name in lists.items() if column in selected))
        paginator = Paginator(ebs, 100)
        context['ebno'] = paginator.count
        if context['format'] == 'html':
            context['page_of_EBs'] = paginator.get_page(self.request.GET.get('page', 1))
        else:
            context['page_of_EBs'] = InChunks(ebs, paginator.count)

        return context

    def get_queryset(self):
        # store search criteria for pagination:
        self.search_criteria = self.request.get_full_path()
        # self.search_criteria = self.request.GET.dict()
        # self.search_criteria = {c: search_criteria[c][0] for c in search_criteria.keys()}

        # check if quicksearch (by TIC) called the view:
        tic_query = self.request.GET.get('tic', None)
        if tic_query:
            # TESS IDs are stored as integers but shown zero-padded, and may be pasted
            # with a 'TIC' prefix; ordering by ID lists an exact match first:
            tess_id = re.sub(r'^tic\s*', '', tic_query.strip(), flags=re.IGNORECASE).lstrip('0') or '0'
            self.object_list = (
                EB.objects.visible_to(self.request.user).shown()
                .filter(tic__tess_id__icontains=tess_id).order_by('tic__tess_id', 'signal_id')
            )

        else:
            # order by what the form offers (anything else is ignored); TESS ID and
            # signal break the ties, so that pages are stable:
            ordering = [
                field for field in (self.request.GET.get('order_by'), self.request.GET.get('then_order_by'))
                if field in self.orderings
            ] + ['tic__tess_id', 'signal_id']

            conditions, filter_list = self.filter()

            self.object_list = EB.objects.visible_to(self.request.user)
            if any(lookup.startswith('nsectors__') for lookup in filter_list):
                sectors = TIC.sectors.through.objects.filter(tic_id=OuterRef('tic_id')).order_by()
                number = sectors.values('tic_id').annotate(number=Count('pk')).values('number')
                self.object_list = self.object_list.annotate(nsectors=Coalesce(Subquery(number), 0))
            self.object_list = self.object_list.filter(*conditions, **filter_list).order_by(*ordering)

        return self.object_list


class EphemView(LoginRequiredMixin, TemplateView):
    # a curators' page: it lists all ephemerides of the TIC, also those of signals that are not public.
    template_name = 'catalog/ephem.html'

    def get_context_data(self, **kwargs):
        context = super().get_context_data(**kwargs)
        tess_id = context.get('tess_id', None)
        context['signal_id'] = context.get('signal_id', 1)
        context['tic'] = get_object_or_404(TIC, tess_id=tess_id)
        context['list_of_ebs'] = EB.objects.filter(tic__tess_id=tess_id)

        try:
            context['bokeh_script'], context['bokeh_div'] = create_ephemeris_ui(tess_id)
        except FileNotFoundError:  # the template asks for the data to be syndicated first
            context['bokeh_script'] = context['bokeh_div'] = None
        except NoLightCurveData:  # the template says so
            context['bokeh_script'] = context['bokeh_div'] = None
            context['no_data'] = True

        return context


class TriageView(LoginRequiredMixin, TemplateView):
    # a curators' page; what it shows and does is in triage.py, and how in triage.js.
    template_name = 'catalog/triage.html'

    def get_context_data(self, **kwargs):
        context = super().get_context_data(**kwargs)
        tic = context['tic'] = get_object_or_404(TIC, tess_id=context['tess_id'])

        def template(name, **kwargs):
            """The address of a page or an API of any star, for triage.js to fill in which."""
            return reverse(name, kwargs={'tess_id': 0, **kwargs}).replace('/0', '/TESS_ID', 1)

        context['config'] = {
            'state': triage.state(tic),
            'radius': triage.RADIUS,
            'dispositions': Disposition.choices,
            'own_brightness': [name for name in supported_provenances() if get_provenance(name).own_brightness],
            'opacities': OPACITIES,
            'plots': create_comparison_ui(),
            'urls': {
                'triage': reverse('triage_api', kwargs={'tess_id': tic.tess_id}),
                'neighbors': reverse('neighbors', kwargs={'tess_id': tic.tess_id}),
                'depths': reverse('depths', kwargs={'tess_id': tic.tess_id}),
                'add': reverse('add_or_update_tic'),
                'syndicate': reverse('syndicate_data'),
                'page': template('details'),
                'ephemerides': template('ephemeris_inspector'),
                'lightcurve': template('lightcurve', provenance='PROVENANCE'),
            },
        }
        return context


class ChangePasswordView(PasswordChangeView):
    form_class = PasswordChangeForm
    success_url = reverse_lazy('profile')
    template_name = 'registration/change_password.html'


class ResetPasswordView(PasswordResetView):
    form_class = PasswordResetForm
    success_url = reverse_lazy('login')
    template_name = 'registration/reset_password.html'


class GoodbyeView(LogoutView):
    template_name = 'registration/goodbye.html'

    def post(self, request):
        logout(request)
        return render(request, 'registration/goodbye.html')


class TestApiView(TemplateView):
    template_name = 'catalog/test_api.html'

    def get_context_data(self, **kwargs):
        context = super().get_context_data(**kwargs)
        return context


@method_decorator(login_required, name='dispatch')
class ApiTestView(View):
    """
    Tests the API.

    Returns:
    --------
    JsonResponse
    """

    def post(self, request):
        return JsonResponse({
            'status': 'success',
        })


@method_decorator(login_required, name='dispatch')
class ApiTestErrorView(View):
    """
    Tests the API error handling.
    """
    
    def post(self, request):
        raise ValueError("This is a test error for the API.")


def redirect_back(request, tess_id):
    """
    Goes back to the page the request came from, if it is on this site; without
    a Referer (say, under a strict referrer policy), to the TIC's page, or to the
    main page if the TIC is not in the database.
    """

    referer = request.META.get('HTTP_REFERER')
    if url_has_allowed_host_and_scheme(referer, allowed_hosts={request.get_host()}, require_https=request.is_secure()):
        return redirect(referer)
    if TIC.objects.filter(tess_id=tess_id).exists():
        return redirect(reverse('details', kwargs={'tess_id': tess_id}))
    return redirect('main')


def run_job(request, kind, tess_id, **options):
    """
    Runs a job for a TIC (see jobs.py). A request that accepts JSON, as the TIC page's
    buttons send, gets the job's status as soon as it has started, and polls the job
    for its progress. Any other request waits for the job to finish and goes back to
    the page it came from, with messages that say how it went.
    """

    username = request.user.get_username()
    if 'application/json' in request.headers.get('Accept', ''):
        job = jobs.start(kind, tess_id, username, **options)
        return JsonResponse(jobs.status(job), status=202)

    job = jobs.start(kind, tess_id, username, background=False, **options)
    levels = {'info': messages.INFO, 'success': messages.SUCCESS, 'warning': messages.WARNING, 'error': messages.ERROR}
    for level, text in job.messages:
        messages.add_message(request, levels[level], text)
    return redirect_back(request, tess_id)


@method_decorator(login_required, name='dispatch')
class ApiJobView(View):
    """The progress of a job (see jobs.status), for the page that started it to show."""

    def get(self, request, job_id):
        return JsonResponse(jobs.status(get_object_or_404(Job, pk=job_id)))


@method_decorator(login_required, name='dispatch')
class ApiSyndicateDataView(View):
    """
    Syndicates the light curves of a TIC, attaches their periodograms and makes the
    plots of the TIC's pages that are missing, as a job (see run_job).

    POST parameters:
    ----------------
    tess_id: int
        TIC ID to syndicate data for.
    force_overwrite: str, optional
        'true', 'on', 'yes' or '1' (in any case) to syndicate the data again even if
        the syndicated file is up to date, and to draw all the plots anew.
    """

    def post(self, request):
        data = request.POST

        tess_id = data.get('tess_id', None)
        if tess_id is None:
            return JsonResponse({
                'status': 'failure',
                'error': 'tess_id not provided'
            }, status=400)

        try:
            tic = TIC.objects.get(tess_id=tess_id)
        except (TIC.DoesNotExist, ValueError):
            return JsonResponse({
                'status': 'failure',
                'error': f'tess_id {tess_id} not found'
            }, status=400)

        force_overwrite = data.get('force_overwrite', '').strip().lower() in ('true', 'on', 'yes', '1')
        return run_job(request, 'syndicate', tic.tess_id, force_overwrite=force_overwrite)


@method_decorator(login_required, name='dispatch')
class ApiLombScargleView(View):
    def post(self, request):
        try:
            data = json.loads(request.body)

            time = np.array(data.get('time'))
            flux = np.array(data.get('flux'))
            pmin = data.get('pmin', 0.1)
            pmax = data.get('pmax', 10.0)
            pstep = data.get('pstep', 0.001)
            npeaks = data.get('npeaks', 0)

            data = {
                'times': time,
                'fluxes': flux
            }
            # np.savetxt('data.txt', data)
            pgram = pl.run_lombscargle(data, pmin, pmax, pstep, npeaks)

            return JsonResponse({
                'period': pgram['periods'].tolist(),
                'power': pgram['powers'].tolist()
            })
        except Exception as e:
            return JsonResponse({'error': str(e)}, status=400)


@method_decorator(login_required, name='dispatch')
class ApiRefineEphemerisView(View):
    """
    Refines an ephemeris of a TIC with its syndicated light curve (see backend.refine_ephemeris).
    Nothing is stored.

    GET parameters:
    ---------------
    provenance: str
        Of the light curve.
    bjd0, period: float
        The ephemeris to start from.
    start, end: float, optional
        The times to use; by default all of them.
    """

    def get(self, request, tess_id):
        provenance = request.GET.get('provenance', '')
        try:
            lc = backend.load_data(tess_id, provenance=provenance)[provenance]
        except (FileNotFoundError, KeyError, ValueError):
            return JsonResponse({'error': 'there is no such light curve'}, status=404)

        times, fluxes = np.asarray(lc['times'], 'f8'), np.asarray(lc['fluxes'], 'f8')
        try:
            numbers = read_ephemeris(request.GET)
            used = (times >= numbers.get('start', -np.inf)) & (times <= numbers.get('end', np.inf))
            bjd0, period, uncertainty = backend.refine_ephemeris(times[used], fluxes[used], numbers['bjd0'], numbers['period'])
        except ValueError as e:
            return JsonResponse({'error': str(e)}, status=400)
        return JsonResponse({'bjd0': bjd0, 'period': period, 'uncertainty': uncertainty})


def is_withheld(tess_id, user):
    """Whether the data of a TIC are not for `user` to see yet, as all of its EBs are staged."""
    ebs = EB.objects.filter(tic__tess_id=tess_id)
    return ebs.withheld_from(user).exists() and not ebs.visible_to(user).exists()


class ApiLightCurveView(View):
    """
    The syndicated light curve of one provenance of a TIC, for the pages to plot: the
    times of its n points as 64-bit floats, followed by their n fluxes as 32-bit floats,
    all little-endian; 404 if the TIC has not been syndicated or has no data for that
    provenance. Public, unless all EBs of the TIC are staged.
    """

    def get(self, request, tess_id, provenance):
        try:
            if is_withheld(tess_id, request.user):
                raise FileNotFoundError
            lc = backend.load_data(tess_id, provenance=provenance)[provenance]
            if len(lc) <= 1:  # empty, or a placeholder (see backend.is_placeholder)
                raise ValueError
        except (FileNotFoundError, KeyError, ValueError):
            return JsonResponse({'error': f'TIC {tess_id} has no {provenance} light curve'}, status=404)

        data = np.asarray(lc['times'], '<f8').tobytes() + np.asarray(lc['fluxes'], '<f4').tobytes()
        return HttpResponse(data, content_type='application/octet-stream')


class ApiPeriodogramView(View):
    """
    The periodogram attached to the syndicated light curve of one provenance of a TIC,
    as {'period': [...], 'power': [...]}, for the pages to plot; 404 if the TIC has not
    been syndicated or has no periodogram for that provenance, or one with NaNs. Public,
    as the syndicated files themselves are, unless all EBs of the TIC are staged.
    """

    def get(self, request, tess_id, provenance):
        try:
            if is_withheld(tess_id, request.user):
                raise FileNotFoundError
            spd = backend.load_data(tess_id, datatype='spd', provenance=provenance)[provenance]
            if not np.isfinite(spd['powers']).all():  # there is no NaN in JSON
                raise ValueError
        except (FileNotFoundError, KeyError, ValueError):
            return JsonResponse({'error': f'TIC {tess_id} has no stored {provenance} periodogram'}, status=404)

        return JsonResponse({'period': spd['periods'].tolist(), 'power': spd['powers'].tolist()})


@method_decorator(login_required, name='dispatch')
class ApiTicAddView(View):
    """
    Adds a TIC, or refreshes the metadata of a stored one, as a job (see run_job);
    its messages say what changed or why not.
    """

    def post(self, request):
        try:
            tess_id = int(request.POST.get('tess_id', ''))
        except ValueError:
            return JsonResponse({'status': 'failure', 'error': 'tess_id not provided'}, status=400)

        return run_job(request, 'meta', tess_id)


@method_decorator(login_required, name='dispatch')
class ApiTriageView(View):
    """
    What the triage page of a TIC shows (see triage.state), and the changes that it makes:
    a POST does what triage.change() describes, and answers with the `changes` and the new
    `state`, or with the `error` that made it impossible.
    """

    def get(self, request, tess_id):
        return JsonResponse(triage.state(get_object_or_404(TIC, tess_id=tess_id)))

    def post(self, request, tess_id):
        tic = get_object_or_404(TIC, tess_id=tess_id)
        try:
            changes = triage.change(tic, request.POST, request.user)
        except ValidationError as error:
            return JsonResponse({'error': ' '.join(error.messages)}, status=400)
        except ValueError as error:
            return JsonResponse({'error': str(error)}, status=400)
        if 'preview' in request.POST:
            return JsonResponse({'changes': changes})
        return JsonResponse({'changes': changes, 'state': triage.state(tic)})


@method_decorator(login_required, name='dispatch')
class ApiNeighborsView(View):
    """The stars around a TIC, whether or not they are in the database, as MAST lists them (see backend.neighbors)."""

    def get(self, request, tess_id):
        tic = get_object_or_404(TIC, tess_id=tess_id)
        if None in (tic.ra, tic.dec):
            return JsonResponse({'error': f'the position of TIC {tess_id} is not known; refresh its metadata'}, status=400)
        try:
            stars = backend.neighbors(tic.ra, tic.dec, triage.RADIUS)
        except backend.ServiceUnavailable as error:
            return JsonResponse({'error': str(error)}, status=503)
        return JsonResponse({'stars': triage.relate(tic, [star for star in stars if star['tess_id'] != tic.tess_id])})


def read_ephemeris(data):
    """The `bjd0` and `period`, and the `start` and `end` of the times to use if they are given, as numbers; a ValueError if they are not."""
    try:
        numbers = {name: float(data[name]) for name in ('bjd0', 'period', 'start', 'end') if name in data}
    except ValueError:
        numbers = {}
    if not {'bjd0', 'period'} <= set(numbers) or not all(map(math.isfinite, numbers.values())) or numbers['period'] <= 0:
        raise ValueError('bjd0 and period must be given, and all values must be numbers')
    return numbers


@method_decorator(login_required, name='dispatch')
class ApiDepthsView(View):
    """
    The eclipse depths of a TIC and of the stars around it, by TESS ID (see triage.depths).

    GET parameters:
    ---------------
    provenance: str
        Of the light curves to measure them on.
    bjd0, period: float
        The ephemeris.
    start, end: float, optional
        The times to use; by default all of them.

    The answer has the `depths`, the `light_lost`, which can be compared between the stars, and
    `lined_up`, the start and end of the times that they are from if the ephemeris is too far off
    for all of the times that were asked for.
    """

    def get(self, request, tess_id):
        tic = get_object_or_404(TIC, tess_id=tess_id)
        try:
            numbers = read_ephemeris(request.GET)
        except ValueError as e:
            return JsonResponse({'error': str(e)}, status=400)
        return JsonResponse(triage.depths(tic, request.GET.get('provenance', ''), **numbers))


@method_decorator(login_required, name='dispatch')
class ApiEphemAddView(View):
    """
    Adds an ephemeris from the ephemerides page. Duplicates are ignored.
    """

    def post(self, request):
        try:
            data = json.loads(request.body.decode('utf-8'))

            tess_id = data.get('tess_id')
            t0 = data.get('t0')
            period = data.get('period')
            model = data.get('model')
            version = data.get('version')
            reference = data.get('reference')
            attribution = data.get('attribution')

            for name, value in (('t0', t0), ('period', period)):
                if not isinstance(value, (int, float)) or not math.isfinite(value):
                    raise ValueError(f'{name} must be a number.')
            if period <= 0:
                raise ValueError('the period must be positive.')

            if model == 'manual' and attribution == 'self':
                attribution = f'{request.user.first_name} {request.user.last_name}'

            # a repeated commit (a double click, or a retry) finds the stored ephemeris;
            # commits for the same TIC wait on its row lock, so even simultaneous ones do:
            with transaction.atomic():
                tic = TIC.objects.select_for_update().get(tess_id=tess_id)
                eph_source, _ = EphemerisSource.objects.get_or_create(author=attribution, model=model, version=version, reference=reference)
                created = not Ephemeris.objects.filter(tic=tic, source=eph_source, bjd0=t0, period=period).exists()
                if created:
                    Ephemeris.objects.create(tic=tic, source=eph_source, bjd0=t0, period=period)
        except Exception as e:
            return JsonResponse({
                'status': 'failure',
                'error': str(e)
            }, status=400)

        return JsonResponse({'status': 'success', 'created': created})


def profile(request):
    context = {}
    return render(request, 'registration/profile.html', context)
