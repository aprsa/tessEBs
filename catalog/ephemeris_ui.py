from string import Template
from urllib.parse import quote

import numpy as np
from django.urls import reverse

from .models import Ephemeris

from . import backend
from .provenances import by_preference

from bokeh.themes import Theme
from bokeh import events
from bokeh.plotting import figure
from bokeh.models import ColumnDataSource, Div, Spinner, Select, Button, HelpButton, InlineStyleSheet, Paragraph, Tooltip, Dialog, TextInput
from bokeh.models import BoxAnnotation, BoxSelectTool, BoxZoomTool, CrosshairTool, HoverTool, PanTool, ResetTool, SaveTool, WheelZoomTool
from bokeh.models.callbacks import CustomJS
from bokeh.layouts import row, column
from bokeh.embed import components


def _icon(path, color):
    """A 24x24 line drawing of the SVG `path`, as a CSS url()."""
    svg = (
        "<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 24 24' fill='none' "
        f"stroke='{color}' stroke-width='2' stroke-linecap='round' stroke-linejoin='round'><path d='{path}'/></svg>"
    )
    return f'url("data:image/svg+xml,{quote(svg)}")'


# icons for our own drag tools: a periodogram peak and an eclipse, each above a
# left-right arrow; gray like Bokeh's icons, and blue when the tool is selected:
SIDEWAYS = 'M3 19H21M6 16L3 19L6 22M18 16L21 19L18 22'
SET_PERIOD_ICON = 'M2 13H7L8.5 10L10 13H10.5L12 2L13.5 13H15L16 11L17 13H22' + SIDEWAYS
SHIFT_T0_ICON = 'M2 3H7C9 3 10 12 12 12C14 12 15 3 17 3H22' + SIDEWAYS
ICON_COLOR, ACTIVE_COLOR = '#747679', '#267bb6'

# Bokeh marks the selected tool by no more than a thin line along its button, so the
# toolbars look like rows of toggle buttons instead: a selected tool's button is
# filled in, with its icon in blue. This styles Bokeh's own markup (the toolbar's
# .bk-OnOffButton and .bk-ClickButton buttons, .bk-active when selected), which
# a Bokeh upgrade can change; BokehJSTests checks that it is still there. It's
# CSS text rather than an InlineStyleSheet, which could serve only one page's plots:
TOOLBAR_CSS = f"""
    :host {{
        gap: 2px;
        --tessebs-set-period-icon: {_icon(SET_PERIOD_ICON, ICON_COLOR)};
        --tessebs-shift-t0-icon: {_icon(SHIFT_T0_ICON, ICON_COLOR)};
    }}
    .bk-OnOffButton, .bk-ClickButton {{
        --button-border: 0px;  /* no line, and no room kept for it */
        border: none;
        border-radius: 6px;
    }}
    .bk-OnOffButton:hover, .bk-ClickButton:hover {{
        background-color: #ebebeb;
    }}
    .bk-active, .bk-active:hover {{
        background-color: #c3dbeb;
        box-shadow: inset 0 0 0 1px #65a2cb;
        --bokeh-icon-color: {ACTIVE_COLOR};
        --tessebs-set-period-icon: {_icon(SET_PERIOD_ICON, ACTIVE_COLOR)};
        --tessebs-shift-t0-icon: {_icon(SHIFT_T0_ICON, ACTIVE_COLOR)};
    }}
    .bk-divider {{
        margin: 3px 0;
    }}
"""

# the tooltips of Bokeh's tools:
TOOL_DESCRIPTIONS = {
    PanTool: 'Pan: drag to move the plot',
    BoxZoomTool: 'Box zoom: drag a box to zoom in',
    WheelZoomTool: 'Wheel zoom: scroll to zoom in and out',
    SaveTool: 'Save the plot as a PNG image',
    ResetTool: 'Reset the view',
    HoverTool: 'Hover: show the values under the mouse',
    CrosshairTool: 'Crosshair: draw lines through the mouse',
}

# the opacity of the points in the phase plot, by the number of points from which it applies:
# many opaque points would merge into a band that hides shallow eclipses.
OPACITIES = [(100_000, 0.15), (20_000, 0.4), (0, 0.8)]


def style_toolbar(fig):
    """Gives the toolbar of figure `fig` the style and tooltips above, and drops Bokeh's logo."""
    fig.toolbar.logo = None
    fig.toolbar.stylesheets = [TOOLBAR_CSS]
    for tool in fig.toolbar.tools:
        if tool.description is None:
            tool.description = TOOL_DESCRIPTIONS.get(type(tool))


def _drag_tool(icon, description):
    """A toolbar button for a drag of our own (see _on_drag()), with the `icon` variable of TOOLBAR_CSS.

    Bokeh has no custom drag tools, so the button is a box select tool that selects
    nothing and draws no box: like any drag tool, selecting it deselects pan and box
    zoom, and the other way around.
    """
    return BoxSelectTool(renderers=[], overlay=BoxAnnotation(visible=False), icon=icon, description=description)


def _on_drag(fig, tool, args, start, drag):
    """Runs the JS code `drag` while the mouse drags across figure `fig` with `tool` selected.

    The code finds the mouse's x in data coordinates in cb_obj.x, the objects in `args`
    under their names, and in `grip` the list that the JS expression `start` gave at
    the start of the drag (what the drag holds on to). Bokeh sends pan events only if
    the mouse moves off within 300 ms of the press; held still first, the drag is a
    press, followed by plain mouse moves and a press-up. Both kinds are followed; the
    tool's tags keep which one is in progress, and the grip.
    """
    callback = CustomJS(args=dict(args, tool=tool), code=Template("""
        const [how] = tool.tags;  // how the drag in progress started, if one is
        switch (cb_obj.event_name) {
            case 'panstart':
            case 'press':
                if (!tool.active) {
                    return;
                }
                tool.tags = [cb_obj.event_name, ...($start)];
                break;
            case 'pan':
            case 'panend':
                if (how !== 'panstart') {
                    return;
                }
                break;
            case 'mousemove':
            case 'pressup':
                if (how !== 'press') {
                    return;
                }
                break;
            case 'mouseleave':  // a press released off the plot sends no press-up
                if (how === 'press') {
                    tool.tags = [];
                }
                return;
        }
        const [, ...grip] = tool.tags;
        if (cb_obj.event_name === 'panend' || cb_obj.event_name === 'pressup') {
            tool.tags = [];  // the drag ends where the mouse is released
        }
        $drag
    """).substitute(start=start, drag=drag))
    for event in (events.PanStart, events.Pan, events.PanEnd, events.Press, events.MouseMove, events.PressUp, events.MouseLeave):
        fig.js_on_event(event, callback)


class NoLightCurveData(Exception):
    """None of the syndicated light curves of a TIC has data to show."""


def create_ephemeris_ui(tess_id):
    # the light curves in the syndicated file, which can lack provenances added to
    # the database since (raises FileNotFoundError if the TIC was never syndicated);
    # those without data to show are left out, as MAST has nothing usable for them
    # (or an older version syndicated a placeholder, see backend.is_placeholder):
    lcs = {provenance: lc for provenance, lc in backend.load_data(tess_id, datatype='lc').items() if len(lc) > 1}
    if not lcs:
        raise NoLightCurveData(f'none of the syndicated light curves of TIC {tess_id} has data')
    provenances = list(lcs)

    active_provenance = by_preference(provenances)[0]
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

    # the page comes with the light curve of the active provenance alone; the others are
    # loaded when the provenance is switched (see below), as all of them together can take
    # tens of MB. What the plots show are the selected provenance, thinned, as fluxes or
    # flux differences (see update_display below), and the part of it within the time range
    # of the light curve plot, phased with the ephemeris in the widgets (see update_phases):
    times, fluxes = np.asarray(lc['times'], 'f8'), np.asarray(lc['fluxes'], 'f4')
    displayed_data = ColumnDataSource({'time': times, 'flux': fluxes})
    phased_data = ColumnDataSource({'phase': backend.bjd2phase(times, 0, 1).astype('f4'), 'flux': fluxes})

    # the light curve that these are made from, and its provenance; it is empty until it
    # is first needed, because displayed_data has the same points until then:
    light_curve = ColumnDataSource({'time': [], 'flux': []}, tags=[active_provenance])

    # periodogram of the active provenance, as attached when syndicating; those of the
    # others are loaded along with their light curves. Without one, the plot starts
    # empty and the Lomb-Scargle button below computes it:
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
        output_backend='webgl',
        title=f'TIC {tess_id} timeseries ({active_provenance})',
        x_axis_label='Time [days]',
        y_axis_label='Normalized flux',
        sizing_mode='stretch_width',
        height=300,
    )
    lcf.toolbar.active_inspect = None
    style_toolbar(lcf)

    # dragging across the periodogram sets the period, and across the phase plot
    # shifts t0 (see below), each with a tool of its own; the periodogram opens with
    # box zoom selected, to zoom in on a peak first, and the phase plot with Shift t0:
    spd_set_period = _drag_tool('--tessebs-set-period-icon', 'Set period: drag across the periodogram')
    spd_box_zoom = BoxZoomTool(dimensions='both')
    spdf = figure(
        tools=[CrosshairTool(), spd_set_period, PanTool(), spd_box_zoom, ResetTool()],
        output_backend='webgl',
        active_drag=spd_box_zoom,
        title=spd_title,
        x_axis_label='Period [days]',
        y_axis_label='Power',
        sizing_mode='stretch_width',
        height=300,
    )
    style_toolbar(spdf)

    ph_shift_t0 = _drag_tool('--tessebs-shift-t0-icon', 'Shift t0: drag the light curve sideways')
    phf = figure(
        tools=[ph_shift_t0, PanTool(), BoxZoomTool(dimensions='both'), WheelZoomTool(), SaveTool(), ResetTool()],
        output_backend='webgl',
        active_drag=ph_shift_t0,
        title=f'TIC {tess_id} phase plot',
        x_axis_label='Phase',
        y_axis_label='Normalized flux',
        sizing_mode='stretch_width',
        height_policy='fixed',
        width=45,
        height=300,
    )
    style_toolbar(phf)

    # Callback definitions:
    def update_display(args):
        # every thinning-th point of the loaded light curve, as fluxes or flux differences;
        # the widgets are read when it runs, so a change to one of them keeps the others' values:
        callback = CustomJS(
            args=args,
            code="""
                if (light_curve.data.time.length === 0) {  // the one that the page came with
                    light_curve.data.time = displayed.data.time;
                    light_curve.data.flux = displayed.data.flux;
                }
                const full = light_curve.data;
                const step = thinning_widget.value || 1;
                const differences = yaxis_widget.value !== 'flux';

                const length = full.time.length, n = Math.ceil(length / step);
                const time = new Float64Array(n), flux = new Float32Array(n);
                for (let i = 0, j = 0; i < length; i += step, j++) {
                    time[j] = full.time[i];
                    flux[j] = differences ? full.flux[Math.min(i + 1, length - 1)] - full.flux[i] : full.flux[i];
                }
                displayed.data = {time, flux};
            """
        )
        return callback

    def update_phases(args):
        # the displayed points within the time range of the light curve plot, phased with
        # the ephemeris in the widgets, as in backend.bjd2phase:
        callback = CustomJS(
            args=args,
            code="""
                const {time, flux} = displayed.data;
                const start = time_range.start ?? -Infinity, end = time_range.end ?? Infinity;
                const t0 = t0_widget.value;
                const P = period_widget.value;

                function mod(n, m) {
                    return ((n % m) + m) % m;
                }

                const phase = new Float32Array(time.length), phased_flux = new Float32Array(time.length);
                let n = 0;
                for (let i = 0; i < time.length; i++) {
                    if (time[i] < start || time[i] > end) {
                        continue;
                    }
                    phase[n] = -0.5 + mod(time[i] - t0 - 0.5 * P, P) / P;
                    phased_flux[n] = flux[i];
                    n++;
                }
                const [, opacity] = opacities.find(([points]) => n >= points);
                markers.setv({fill_alpha: opacity, line_alpha: opacity});
                phased.data = {phase: phase.slice(0, n), flux: phased_flux.slice(0, n)};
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

    # the half and double period buttons also pan a zoomed-in periodogram to the new
    # period, keeping its zoom; the view is centered on it, but stays on the periodogram:
    change_period = """
        period.value *= factor;

        let low = Infinity, high = -Infinity;
        for (const p of spd.data.period) {
            low = Math.min(low, p);
            high = Math.max(high, p);
        }
        const width = fig.x_range.end - fig.x_range.start;
        if (width < high - low) {  // zoomed in; a view of all of it stays as it is
            const start = Math.min(Math.max(period.value - width / 2, low), high - width);
            fig.x_range.setv({start: start, end: start + width});
        }
    """

    half_period_button = Button(
        label='Half period',
        button_type='default',
        width=120,
        height=35,
    )

    half_period_button.js_on_click(CustomJS(args=dict(period=period_widget, spd=spd_data, fig=spdf, factor=0.5), code=change_period))

    double_period_button = Button(
        label='Double period',
        button_type='default',
        width=120,
        height=35,
    )

    double_period_button.js_on_click(CustomJS(args=dict(period=period_widget, spd=spd_data, fig=spdf, factor=2), code=change_period))

    harmonic_row = row(
        children=[
            half_period_button,
            double_period_button,
        ],
        sizing_mode='stretch_width',
    )

    # refining starts from the ephemeris in the widgets and uses the data that the phase plot
    # shows, but not thinned (see ApiRefineEphemerisView); undo brings back what was there before:
    refine_button = Button(
        label='Refine',
        button_type='default',
        width=120,
        height=35,
    )

    undo_button = Button(
        label='Undo',
        button_type='default',
        width=120,
        height=35,
        disabled=True,
    )

    refine_note = Paragraph(text='', width=250, visible=False)

    refine_button.js_on_click(CustomJS(
        args=dict(
            button=refine_button, undo=undo_button, note=refine_note, t0=t0_widget, period=period_widget,
            light_curve=light_curve, time_range=lcf.x_range, url=reverse('refine_ephemeris', kwargs={'tess_id': tess_id}),
        ),
        code="""
            const before = [t0.value, period.value];
            const query = new URLSearchParams({provenance: light_curve.tags[0], bjd0: before[0], period: before[1]});
            for (const bound of ['start', 'end']) {
                if (Number.isFinite(time_range[bound])) {
                    query.set(bound, time_range[bound]);
                }
            }
            const say = text => { note.text = text; note.visible = true; };

            button.disabled = true;
            say('Refining...');
            fetch(`${url}?${query}`, {headers: {'Accept': 'application/json'}})
                .then(response => response.json().catch(() => {
                    // not the API's answer, say a login page after the session expired:
                    return {error: `unexpected response from the server (${response.status} ${response.statusText})`};
                }))
                .then(data => {
                    if (data.error) {
                        throw new Error(data.error);
                    }
                    if (t0.value !== before[0] || period.value !== before[1]) {
                        say('Not refined: the ephemeris was changed meanwhile.');
                        return;
                    }
                    undo.tags = before;
                    undo.disabled = false;
                    t0.value = data.bjd0;
                    note.tags = [data.period];
                    period.value = data.period;
                    // the uncertainty with two digits, and the period with as many decimals:
                    const decimals = Math.min(Math.max(1 - Math.floor(Math.log10(data.uncertainty)), 0), 10);
                    say(`P = ${data.period.toFixed(decimals)} \u00b1 ${data.uncertainty.toFixed(decimals)} days`);
                })
                .catch(error => say(`Not refined: ${error.message}.`))
                .finally(() => { button.disabled = false; });
        """,
    ))

    undo_button.js_on_click(CustomJS(
        args=dict(undo=undo_button, t0=t0_widget, period=period_widget),
        code="""
            [t0.value, period.value] = undo.tags;
            undo.disabled = true;
        """,
    ))

    # the note is about the period that was found, which its tags have; it goes when another one is set:
    period_widget.js_on_change('value', CustomJS(args=dict(note=refine_note), code="""
        if (cb_obj.value !== note.tags[0]) {
            note.visible = false;
        }
    """))

    refine_row = row(children=[refine_button, undo_button], sizing_mode='stretch_width')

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
                button=run_ls_widget, source=displayed_data, light_curve=light_curve, spd=spd_data, fig=lcf, spd_fig=spdf,
                tess_id=tess_id, provenance_widget=provenance_widget, pmin=pmin_widget, pmax=pmax_widget, pstep=pstep_widget,
            ),
            code="""
            // disable the button while the calculation is running:
            button.disabled = true;

            // the provenance whose data it runs on; a result that comes back after
            // the provenance was switched is not shown:
            const [provenance] = light_curve.tags;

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
            const filtered_flux = Array.from(indices.map(i => source.data['flux'][i]));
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

    # a click on the periodogram sets the period to the one under the mouse, whichever
    # tool is selected, and so does dragging across it with Set period selected; the
    # phase plot follows the period as it changes:
    set_period = """
        if (cb_obj.x > 0) {
            period.value = cb_obj.x;
        }
    """
    spdf.js_on_event(events.Tap, CustomJS(args=dict(period=period_widget), code=set_period))
    _on_drag(spdf, spd_set_period, dict(period=period_widget), start='[]', drag=set_period)

    # dragging across the phase plot with Shift t0 selected slides the light curve along
    # with the mouse: t0 shifts by the period times the phase dragged across, and the
    # phase plot follows t0 as it changes. The drag holds on to the phase it started at,
    # and to t0 then:
    _on_drag(phf, ph_shift_t0, dict(t0=t0_widget, period=period_widget), start='[cb_obj.x, t0.value]', drag="""
        const [phase, start] = grip;
        const P = period.value;
        let value = start - (cb_obj.x - phase) * P;
        if (value < t0.low) {
            value += Math.ceil((t0.low - value) / P) * P;  // the same phasing, whole periods later
        }
        t0.value = value;
    """)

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
            refine_row,
            refine_note,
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
    lcf.scatter('time', 'flux', size=2, color='blue', source=displayed_data)
    spdf.line('period', 'power', color='blue', source=spd_data)

    opacity = next(opacity for points, opacity in OPACITIES if len(lc) >= points)
    ph_plot = phf.scatter('phase', 'flux', size=2, color='blue', alpha=opacity, source=phased_data)

    # Attach callbacks:
    display_callback = update_display(args={
        'light_curve': light_curve,
        'displayed': displayed_data,
        'thinning_widget': thinning_widget,
        'yaxis_widget': yaxis_widget,
    })
    light_curve.js_on_change('data', display_callback)
    for widget in (thinning_widget, yaxis_widget):
        widget.js_on_change('value', display_callback)

    # the phase plot shows only the points within the time range of the light curve
    # plot, the data the Lomb-Scargle button runs on, so zooming in on part of the
    # light curve phases that part alone:
    phases_callback = update_phases(args={
        'displayed': displayed_data,
        'phased': phased_data,
        'markers': ph_plot.glyph,
        'opacities': OPACITIES,
        'time_range': lcf.x_range,
        't0_widget': t0_widget,
        'period_widget': period_widget,
    })
    displayed_data.js_on_change('data', phases_callback)
    for bound in ('start', 'end'):
        lcf.x_range.js_on_change(bound, phases_callback)
    for widget in (t0_widget, period_widget):
        widget.js_on_change('value', phases_callback)

    # the plots keep the old light curve until the one of the selected provenance has
    # loaded (see ApiLightCurveView for its format); if it cannot be, the selection goes back:
    provenance_widget.js_on_change('value', CustomJS(
        args=dict(
            light_curve=light_curve, fig=lcf, tess_id=tess_id,
            url=reverse('lightcurve', kwargs={'tess_id': tess_id, 'provenance': 'PROVENANCE'}),
        ),
        code="""
            const provenance = cb_obj.value;
            const title = note => { fig.title.text = `TIC ${tess_id} timeseries (${provenance}${note})`; };

            if (provenance === light_curve.tags[0]) {
                title('');
                return;
            }
            title(': loading');
            fetch(url.replace('PROVENANCE', encodeURIComponent(provenance)))
                .then(response => {
                    if (!response.ok) {
                        throw new Error(`${response.status} ${response.statusText}`);
                    }
                    return response.arrayBuffer();
                })
                .then(buffer => {
                    if (cb_obj.value !== provenance) {
                        return;  // switched again meanwhile; that switch loads its own
                    }
                    const n = buffer.byteLength / 12;
                    light_curve.tags = [provenance];
                    light_curve.data = {time: new Float64Array(buffer, 0, n), flux: new Float32Array(buffer, 8 * n, n)};
                    title('');
                })
                .catch(error => {
                    console.error('Error:', error);
                    if (cb_obj.value === provenance) {
                        alert(`The ${provenance} light curve could not be loaded: ${error.message}`);
                        cb_obj.value = light_curve.tags[0];
                    }
                });
        """,
    ))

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
