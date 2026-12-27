"""
The plots of a TIC's page: its light curve, and below it the phase plot and the periodogram.

They are made empty, and are the same for every TIC; lightcurves.js loads the data into them.
"""

from functools import lru_cache

from bokeh.embed import components
from bokeh.models import ColumnDataSource, Range1d, Span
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


@lru_cache(maxsize=1)
def create_lightcurve_ui():
    """
    The script and the divs ('lc', 'ph' and 'spd') of the plots, for a template. They have
    nothing in them that depends on the TIC, so they are made once for all pages.
    lightcurves.js finds what it fills in or changes by the names given here.
    """

    def source(name, *columns):
        return ColumnDataSource({column: [] for column in columns}, name=name)

    # the ranges are set along with the data:
    lcf = _figure(
        height=280, x_range=Range1d(name='time-range'), y_range=Range1d(name='flux-range'),
        x_axis_label='Time [BJD \N{MINUS SIGN} 2457000]', y_axis_label='Normalized flux',
    )
    lcf.scatter('time', 'flux', source=source('light-curve', 'time', 'flux'), size=2, color=COLOR, alpha=0.8)

    phf = _figure(
        height=320, x_range=Range1d(-0.6, 0.6), y_range=Range1d(name='phased-flux-range'),
        x_axis_label='Phase', y_axis_label='Normalized flux', title='',
    )
    phf.title.name = 'phase-title'
    points = phf.scatter('phase', 'flux', source=source('phased', 'phase', 'flux'), size=2, color=COLOR)
    points.glyph.name = 'phased-points'

    spdf = _figure(
        height=320, x_range=Range1d(name='period-range'), y_range=Range1d(1, 10, name='power-range'), y_axis_type='log',
        x_axis_label='Period [days]', y_axis_label='Lomb-Scargle power', title='',
    )
    spdf.title.name = 'periodogram-title'
    spdf.line('period', 'power', source=source('periodogram', 'period', 'power'), color=COLOR)
    spdf.add_layout(Span(name='period-mark', dimension='height', line_color=MARK_COLOR, line_dash='dashed', visible=False))

    return components({'lc': lcf, 'ph': phf, 'spd': spdf})
