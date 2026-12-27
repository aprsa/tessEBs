"""
The plots of a TIC's page (its light curve, and below it the phase plot and the periodogram)
and those of a star on the triage page (its light curve and the phase plot).

They are made empty, and are the same for every TIC; lightcurves.js and triage.js load the
data into them, and find what they fill in or change by the names given here.
"""

from functools import lru_cache

from bokeh.embed import components, json_item
from bokeh.layouts import column
from bokeh.models import ColumnDataSource, CrosshairTool, Range1d, Span
from bokeh.plotting import figure

from .ephemeris_ui import style_toolbar

COLOR, MARK_COLOR = '#2b71b1', '#c0392b'


def _figure(**kwargs):
    fig = figure(
        tools='pan,box_zoom,wheel_zoom,save,reset',
        active_drag='box_zoom',
        output_backend='webgl',
        sizing_mode='stretch_width',
        **kwargs,
    )
    style_toolbar(fig)
    fig.axis.axis_label_text_font_style = 'normal'
    fig.axis.axis_label_text_font_size = '11pt'
    fig.axis.major_label_text_font_size = '10pt'
    fig.title.text_font_size = '11pt'
    fig.xgrid.grid_line_color = None
    return fig


def _source(name, *columns):
    return ColumnDataSource({column: [] for column in columns}, name=name)


# the ranges that have only a name are set along with the data:

def _light_curve(height):
    fig = _figure(
        height=height, x_range=Range1d(name='time-range'), y_range=Range1d(name='flux-range'),
        x_axis_label='Time [BJD \N{MINUS SIGN} 2457000]', y_axis_label='Normalized flux',
    )
    fig.scatter('time', 'flux', source=_source('light-curve', 'time', 'flux'), size=2, color=COLOR, alpha=0.8)
    return fig


def _phase_plot(height):
    fig = _figure(
        height=height, x_range=Range1d(-0.6, 0.6, name='phase-range'), y_range=Range1d(name='phased-flux-range'),
        x_axis_label='Phase', y_axis_label='Normalized flux', title='',
    )
    fig.title.name = 'phase-title'
    points = fig.scatter('phase', 'flux', source=_source('phased', 'phase', 'flux'), size=2, color=COLOR)
    points.glyph.name = 'phased-points'
    return fig


@lru_cache(maxsize=1)
def create_lightcurve_ui():
    """
    The script and the divs ('lc', 'ph' and 'spd') of the plots of a TIC's page, for a template.
    They have nothing in them that depends on the TIC, so they are made once for all pages.
    """

    spdf = _figure(
        height=320, x_range=Range1d(name='period-range'), y_range=Range1d(1, 10, name='power-range'), y_axis_type='log',
        x_axis_label='Period [days]', y_axis_label='Lomb-Scargle power', title='',
    )
    spdf.title.name = 'periodogram-title'
    spdf.line('period', 'power', source=_source('periodogram', 'period', 'power'), color=COLOR)
    spdf.add_layout(Span(name='period-mark', dimension='height', line_color=MARK_COLOR, line_dash='dashed', visible=False))

    return components({'lc': _light_curve(280), 'ph': _phase_plot(320), 'spd': spdf})


@lru_cache(maxsize=1)
def create_comparison_ui():
    """
    The plots of one star on the triage page, as the JSON that Bokeh.embed.embed_item() takes;
    triage.js embeds them once for each star that is compared. The lines that follow the mouse
    have names as well, so that it can move them on all of the stars at once.
    """

    lcf, phf = _light_curve(250), _phase_plot(300)
    for fig, name in ((lcf, 'time-cursor'), (phf, 'phase-cursor')):
        fig.add_tools(CrosshairTool(overlay=Span(name=name, dimension='height', line_color='#191919')))
        style_toolbar(fig)
    return json_item(column(lcf, phf, sizing_mode='stretch_width'))
