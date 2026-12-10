import numpy as np
from django.urls import reverse

from .models import Ephemeris

from . import backend

from bokeh.themes import Theme
from bokeh import events
from bokeh.plotting import figure
from bokeh.models import ColumnDataSource, Div, Spinner, Select, Button, HelpButton, InlineStyleSheet, Tooltip, Dialog, TextInput
from bokeh.models import BoxZoomTool, CrosshairTool, PanTool, ResetTool
from bokeh.models.callbacks import CustomJS
from bokeh.layouts import row, column
from bokeh.embed import components


def create_ephemeris_ui(tess_id):
    # the light curves in the syndicated file, which can lack provenances added to
    # the database since (raises FileNotFoundError if the TIC was never syndicated):
    lcs = backend.load_data(tess_id, datatype='lc')
    provenances = list(lcs)

    active_provenance = 'TESS-SPOC' if 'TESS-SPOC' in provenances else provenances[0]
    lc = lcs[active_provenance]

    # TODO: move this to css if possible:
    theme = Theme('catalog/ephemeris_theme.yaml')

    stylesheet = InlineStyleSheet(
        css="""
        .bk-btn {
            background-color: #94b7d7;
            color: black;
            font-size: 11pt;
            font-family: times;
            # font-weight: bold;
            border: 1px solid black;
            border-radius: 4px;
            padding: 4px 6px 6px 6px;
            margin: 2px;
        }
        .bk-btn:hover {
            background-color: #4972ad;
            color: black;
            font-size: 11pt;
            font-family: times;
            border: 1px solid black;
            border-radius: 4px;
            padding: 4px 6px 6px 6px;
            margin: 0px;
        }
        """
    )

    original_data = {provenance: ColumnDataSource({
        'time': lcs[provenance]['times'],
        'flux': lcs[provenance]['fluxes'],
        'dflux': np.diff(lcs[provenance]['fluxes'], append=[lcs[provenance]['fluxes'][-1],]),
    }) for provenance in provenances}

    # data that will be displayed: the selected provenance, thinned and phased with
    # the ephemeris in the widgets (see update_display below):
    displayed_data = ColumnDataSource({
        'time': lc['times'],
        'phase': backend.bjd2phase(lc['times'], 0, 1),
        'flux': lc['fluxes'],
        'dflux': np.diff(lc['fluxes'], append=[lc['fluxes'][-1],]),
    })

    # periodogram of the active provenance, as attached when syndicating; the other
    # provenances are loaded when the provenance is switched (see below), as sending
    # them all with the page would nearly double its size. Without one, the plot
    # starts empty and the Lomb-Scargle button below computes it:
    try:
        spd = backend.load_data(tess_id, datatype='spd', provenance=active_provenance)[active_provenance]
        spd_title = f'TIC {tess_id} periodogram ({active_provenance})'
    except KeyError:
        spd = {'periods': [], 'powers': []}
        spd_title = f'TIC {tess_id} periodogram ({active_provenance}: none stored, run Lomb-Scargle)'

    spd_data = ColumnDataSource({
        'period': spd['periods'],
        'power': spd['powers'],
    })

    # figure definitions:
    tooltips = [
        ('coords', '@time{0.000}, @flux'),
    ]

    lcf = figure(
        tools='pan,box_zoom,save,reset',  # also available: help, hover, box_select, wheel_zoom, lasso_select, poly_select, tap, crosshair
        tooltips=tooltips,
        active_drag='box_zoom',
        title=f'TIC {tess_id} timeseries',
        x_axis_label='Time [days]',
        y_axis_label='Normalized flux',
        sizing_mode='stretch_width',
        height=300,
    )
    lcf.toolbar.active_inspect = None
    lcf.toolbar.logo = None

    # the periodogram's drag tools are kept at hand: with neither selected, dragging
    # across the periodogram sets the period instead (see below):
    spd_pan, spd_zoom = PanTool(), BoxZoomTool()
    spdf = figure(
        tools=[CrosshairTool(), spd_pan, spd_zoom, ResetTool()],
        active_drag=spd_zoom,
        title=spd_title,
        x_axis_label='Period [days]',
        y_axis_label='Power',
        sizing_mode='stretch_width',
        height=300,
    )
    spdf.toolbar.logo = None

    phf = figure(
        tools='pan,box_zoom,wheel_zoom,save,reset',
        active_drag='box_zoom',
        title=f'TIC {tess_id} phase plot',
        x_axis_label='Phase',
        y_axis_label='Normalized flux',
        sizing_mode='stretch_width',
        height_policy='fixed',
        width=45,
        height=300,
    )
    phf.toolbar.logo = None

    # Callback definitions:
    def switch_yaxis(args):
        callback = CustomJS(
            args=args,
            code="""
                const yaxis = cb_obj.value;
                const data = source.data;

                plots.forEach(plot => {
                    if (yaxis === 'flux') {
                        plot.glyph.y = {'field': 'flux'};
                    } else {
                        plot.glyph.y = {'field': 'dflux'};
                    }
                });

                source.change.emit();
            """
        )
        return callback

    def update_display(args):
        # every thinning-th point of the selected provenance, phased with the
        # ephemeris in the widgets, as in backend.bjd2phase; the widgets are read
        # when it runs, so a change to any one of them keeps the others' values:
        callback = CustomJS(
            args=args,
            code="""
                const full = original[provenance_widget.value].data;
                const step = thinning_widget.value;
                const t0 = t0_widget.value;
                const P = period_widget.value;

                function mod(n, m) {
                    return ((n % m) + m) % m;
                }

                const time = [], phase = [], flux = [], dflux = [];
                for (let i = 0; i < full.time.length; i += step) {
                    time.push(full.time[i]);
                    phase.push(-0.5 + mod(full.time[i] - t0 - 0.5 * P, P) / P);
                    flux.push(full.flux[i]);
                    dflux.push(full.dflux[i]);
                }
                displayed.data = {time, phase, flux, dflux};
            """
        )
        return callback

    def apply_ephem(args):
        callback = CustomJS(
            args=args,
            code="""
                t0_widget.value = t0;
                period_widget.value = period;
            """
        )
        return callback

    # widget definitions:
    provenance_widget = Select(
        title='Provenance:',
        value=active_provenance,
        options=provenances,
    )

    t0_widget = Spinner(
        title='t0 [days]:',
        low=0,
        high=1e10,
        step=lc['times'][1]-lc['times'][0],
        value=0.0,
        format='0.00000000',
    )

    period_widget = Spinner(
        title='Period [days]:',
        low=lc['times'][1]-lc['times'][0],
        high=(lc['times'][-1]-lc['times'][0])/2,
        step=lc['times'][1]-lc['times'][0],
        value=1.0,
        format='1.00000000',
    )

    half_period_button = Button(
        label='Half period',
        button_type='default',
        width=120,
        height=35,
    )

    half_period_button.js_on_click(CustomJS(
        args=dict(period=period_widget),
        code="""
            period.value /= 2;
        """
    ))

    double_period_button = Button(
        label='Double period',
        button_type='default',
        width=120,
        height=35,
    )

    double_period_button.js_on_click(CustomJS(
        args=dict(period=period_widget),
        code="""
            period.value *= 2;
        """
    ))

    harmonic_row = row(
        children=[
            half_period_button,
            double_period_button,
        ],
        sizing_mode='stretch_width',
    )

    yaxis_widget = Select(
        title='Displayed quantity:',
        value='flux',
        options=['flux', 'flux differences'],
    )

    thinning_widget = Spinner(
        title='Data thinning:',
        low=1,
        high=100,
        step=1,
        value=1,
        format='1',
    )

    ephem_rows = []
    for ephem in Ephemeris.objects.filter(tic__tess_id=tess_id):
        button = Button(
            label=f'{ephem.bjd0 or 0:.6f} + E x {ephem.period or 1:.6f}',
            button_type='light',
            width=194,
            height=35,
            stylesheets=[stylesheet]
        )
        button.js_on_click(apply_ephem(
            args={
                't0': ephem.bjd0,
                'period': ephem.period,
                't0_widget': t0_widget,
                'period_widget': period_widget
            }))
        tooltip = Tooltip(content=f'source: {ephem.source.author} ({ephem.source.model})', position='right')
        help_button = HelpButton(tooltip=tooltip)
        ephem_rows.append(row([button, help_button]))

    add_ephem_widget = Button(
        label='Add new ephemeris',
        button_type='default',
        width=250,
        height=35,
    )

    pmin_widget = Spinner(
        title='Minimum period [days]:',
        low=0.1,
        high=1000,
        step=0.1,
        value=0.1,
        format='0.0',
    )

    pmax_widget = Spinner(
        title='Maximum period [days]:',
        low=0.1,
        high=1000,
        step=0.1,
        value=1,
        format='0.0',
    )

    pstep_widget = Spinner(
        title='Step size [days]:',
        low=0.0007,
        high=1.0,
        step=0.0007,
        value=0.0014,
        format='0.0000',
    )

    run_ls_widget = Button(
        label='Run Lomb-Scargle periodogram',
        button_type='default',
        width=250,
        height=35,
    )

    run_ls_widget.js_on_click(
        CustomJS(
            args=dict(
                button=run_ls_widget, source=displayed_data, spd=spd_data, fig=lcf, spd_fig=spdf, tess_id=tess_id,
                provenance_widget=provenance_widget, pmin=pmin_widget, pmax=pmax_widget, pstep=pstep_widget, yaxis_widget=yaxis_widget,
            ),
            code="""
            // disable the button while the calculation is running:
            button.disabled = true;

            // the provenance whose data it runs on; a result that comes back after
            // the provenance was switched is not shown:
            const provenance = provenance_widget.value;

            // allow switching between fluxes and flux differences:
            const yaxis = yaxis_widget.value === 'flux' ? 'flux' : 'dflux';

            // figure out data span to be used for LS:
            const xmin = fig.x_range.start;
            const xmax = fig.x_range.end;
            const x = source.data.time;
            const indices = [];
            for (let i = 0; i < x.length; i++) {
                if (x[i] >= xmin && x[i] <= xmax) {
                    indices.push(i);
                }
            }
            const filtered_time = Array.from(indices.map(i => source.data['time'][i]));
            const filtered_flux = Array.from(indices.map(i => source.data[yaxis][i]));
            console.log('length of the filtered data:', filtered_time.length);

            fetch('/api/lombscargle', {
                method: 'POST',
                headers: {
                    'Content-Type': 'application/json',
                    'X-CSRFToken': document.getElementsByName('csrfmiddlewaretoken')[0].value,
                    'Accept': 'application/json'
                },
                credentials: 'same-origin',
                body: JSON.stringify({
                    'time': filtered_time,
                    'flux': filtered_flux,
                    'pmin': pmin.value,
                    'pmax': pmax.value,
                    'pstep': pstep.value,
                    'npeaks': 0,
                }),
            })
            .then(response => {
                if (!response.ok) {
                    console.log(response);
                    throw new Error('Failed to parse API response.');
                }
                return response.json();
            })
            .then(data => {
                if (provenance_widget.value !== provenance) {
                    console.log(`Lomb-Scargle of ${provenance} not shown: the provenance was switched.`);
                } else if (data.period && data.power) {
                    spd.data = data;
                    spd.change.emit();
                    spd_fig.title.text = `TIC ${tess_id} periodogram (${provenance}, Lomb-Scargle)`;
                } else {
                    console.log('Failed to assign data to the periodogram.');
                }
            })
            .catch(error => {
                console.error('Error:', error);
            })
            .finally(() => {
                button.disabled = false;
            });
            """
            )
    )

    ephem_model_widget = TextInput(
        title='Ephemeris model:',
        value='manual',
    )

    ephem_model_version_widget = TextInput(
        title='Ephemeris model version:',
        value='n/a',
    )

    ephem_model_reference_widget = TextInput(
        title='Ephemeris model reference:',
        value='none',
    )

    ephem_attribution_widget = TextInput(
        title='Ephemeris attribution',
        value='self',
    )

    commit_button = Button(label='Commit', button_type='success', width=250, height=35)
    cancel_button = Button(label='Cancel', button_type='danger', width=250, height=35)

    dialog_content = column(
        children=[
            Div(
                text='PLEASE VERIFY CAREFULLY BEFORE COMMITTING!',
                width=510,
                height=35,
            ),
            row([t0_widget, period_widget]),
            row([ephem_model_widget, ephem_model_version_widget]),
            row([ephem_model_reference_widget, ephem_attribution_widget]),
            row([commit_button, cancel_button]),
        ]
    )

    dialog = Dialog(
        title='Add ephemeris to the database',
        collapsible=False,
        maximizable=False,
        minimizable=False,
        pinnable=False,
        closable=True,
        close_action='hide',
        visible=False,
        syncable=False,
        content=dialog_content,
    )

    commit_button.js_on_click(CustomJS(
        args=dict(
            button=commit_button,
            dialog=dialog,
            tess_id=tess_id,
            t0_widget=t0_widget,
            period_widget=period_widget,
            ephem_model_widget=ephem_model_widget,
            ephem_model_version_widget=ephem_model_version_widget,
            ephem_model_reference_widget=ephem_model_reference_widget,
            ephem_attribution_widget=ephem_attribution_widget
        ),
        code="""
            // one commit at a time, so that a double click does not send it twice:
            button.disabled = true;

            fetch('/api/ephem/add', {
                method: 'POST',
                headers: {
                    'Content-Type': 'application/json',
                    'X-CSRFToken': document.getElementsByName('csrfmiddlewaretoken')[0].value,
                    'Accept': 'application/json'
                },
                body: JSON.stringify({
                    't0': t0_widget.value,
                    'tess_id': tess_id,
                    'period': period_widget.value,
                    'model': ephem_model_widget.value,
                    'version': ephem_model_version_widget.value,
                    'reference': ephem_model_reference_widget.value,
                    'attribution': ephem_attribution_widget.value,
                }),
            })
            .then(response => response.json().catch(() => {
                // not the API's answer, say a login page after the session expired:
                return {error: `unexpected response from the server (${response.status} ${response.statusText})`};
            }))
            .then(data => {
                if (data.status === 'success') {
                    if (data.warning) {
                        alert(data.warning);
                    }
                    // reload the page, which lists the new ephemeris:
                    dialog.visible = false;
                    window.location.reload();
                } else {
                    // the dialog stays open, so the values can be corrected:
                    alert(`The ephemeris was not added: ${data.error || 'unknown error'}`);
                }
            })
            .catch(error => {
                alert(`The ephemeris was not added: ${error}`);
            })
            .finally(() => {
                button.disabled = false;
            });
        """
    ))

    cancel_button.js_on_click(CustomJS(
        args=dict(dialog=dialog),
        code="""
            console.log('hiding the dialog');
            dialog.visible = false;
            dialog.change.emit();
        """
    ))

    add_ephem_widget.js_on_click(CustomJS(
        args=dict(dialog=dialog),
        code="""
            console.log('showing the dialog');
            dialog.visible = true;
            dialog.change.emit();
        """
    ))

    # clicking on the periodogram sets the period to the one under the cursor, and so
    # does dragging across it while neither pan nor box zoom is selected in its toolbar;
    # the phase plot follows the period as it changes:
    set_period = CustomJS(
        args=dict(period=period_widget, drag_tools=[spd_pan, spd_zoom]),
        code="""
            if (cb_obj.event_name !== 'tap' && drag_tools.some(tool => tool.active)) {
                return;  // the drag pans or zooms
            }
            if (cb_obj.x > 0) {
                period.value = cb_obj.x;
            }
        """
    )
    for event in (events.Tap, events.PanStart, events.Pan):
        spdf.js_on_event(event, set_period)

    go_back_button = Button(
        label='Go back',
        button_type='default',
        width=250,
        height=35,
    )
    go_back_button.js_on_click(CustomJS(
        code="window.history.back();"
    ))

    controls = column(
        children=[
            provenance_widget,
            yaxis_widget,
            thinning_widget,
            t0_widget,
            period_widget,
            harmonic_row,
            pmin_widget,
            pmax_widget,
            pstep_widget,
            run_ls_widget,
            *ephem_rows,
            add_ephem_widget,
            go_back_button,
        ],
        sizing_mode='stretch_width',
    )

    # Plot data:
    lc_plot = lcf.scatter('time', 'flux', size=2, color='blue', nonselection_alpha=0.1, source=displayed_data)
    sp_plot = spdf.line('period', 'power', color='blue', source=spd_data)
    ph_plot = phf.scatter('phase', 'flux', size=2, color='blue', nonselection_alpha=0.1, source=displayed_data)

    # Attach callbacks:
    display_callback = update_display(args={
        'original': original_data,
        'displayed': displayed_data,
        'provenance_widget': provenance_widget,
        'thinning_widget': thinning_widget,
        't0_widget': t0_widget,
        'period_widget': period_widget,
    })
    for widget in (provenance_widget, thinning_widget, t0_widget, period_widget):
        widget.js_on_change('value', display_callback)

    # the periodogram follows the provenance: its stored one is loaded on switching,
    # and one computed with the Lomb-Scargle button goes, as it was of the other data:
    provenance_widget.js_on_change('value', CustomJS(
        args=dict(
            spd=spd_data, fig=spdf, tess_id=tess_id,
            url=reverse('periodogram', kwargs={'tess_id': tess_id, 'provenance': 'PROVENANCE'}),
        ),
        code="""
            const provenance = cb_obj.value;
            const title = note => { fig.title.text = `TIC ${tess_id} periodogram (${provenance}${note})`; };

            spd.data = {period: [], power: []};
            title(': loading');
            fetch(url.replace('PROVENANCE', encodeURIComponent(provenance)), {headers: {'Accept': 'application/json'}})
                .then(response => response.ok ? response.json() : null)
                .then(data => {
                    if (cb_obj.value !== provenance) {
                        return;  // switched again meanwhile; that switch loads its own
                    }
                    if (data) {
                        spd.data = data;
                        title('');
                    } else {
                        title(': none stored, run Lomb-Scargle');
                    }
                })
                .catch(error => {
                    console.error('Error:', error);
                    if (cb_obj.value === provenance) {
                        title(': could not be loaded');
                    }
                });
        """,
    ))

    yaxis_widget.js_on_change('value', switch_yaxis(args={'plots': [lc_plot, ph_plot], 'source': displayed_data}))

    # UI layout:
    layout = row(
        children=[
            column(
                children=[controls],
                sizing_mode='fixed',
                width=300
            ),
            column(
                children=[lcf, spdf, phf],
                sizing_mode='stretch_width',
            ),
            # column(
            #     children=[logger],
            #     sizing_mode='fixed',
            #     width=300
            # )
            dialog,
        ],
        sizing_mode='stretch_width',
    )

    return components(layout, theme=theme)
