// The plots of a TIC's page (see lightcurve_ui.py): the light curve of one provenance in
// time, what is in view there phased with the ephemeris of a signal, and the periodogram.
//
// The page has them empty, and in #lightcurves-config what to fill them with: the addresses
// of the light curves and periodograms, and of the page itself, with PROVENANCE where its name
// goes, the ephemeris, and the opacities of the phase plot. They take their place at once but are seen only when
// they are drawn, so that no empty plots flash by while the page loads (.drawing).

(() => {
    const config = JSON.parse(document.getElementById('lightcurves-config').textContent);
    const plots = document.getElementById('lightcurves');
    const select = document.getElementById('provenance');
    const note = document.getElementById('lightcurves-note');
    const {bjd0, period, signal, opacities} = config;

    let shown = null;  // the provenance that the plots show, and its light curve:
    let time = new Float64Array(0), flux = new Float32Array(0), first = 0, last = 0;

    const model = name => Bokeh.documents.map(document => document.get_model_by_name(name)).find(found => found !== null);

    const setRange = (name, start, end) => model(name).setv({start, end, reset_start: start, reset_end: end});

    // The lowest and the highest flux to show, with a margin. Eclipses can be a few points among many
    // thousands, so the lowest one is always in view; of the highest, one in 2000 may be out of it:
    function fluxLimits() {
        const sorted = flux.filter(Number.isFinite).sort();
        const lowest = sorted[0], highest = sorted[Math.floor(0.9995 * (sorted.length - 1))];
        const margin = 0.08 * (highest - lowest) || 0.01;
        return [lowest - margin, highest + margin];
    }

    // Phases the points that are in view in the light curve plot; a tenth of a cycle is repeated on either side:
    function phase() {
        const {start, end} = model('time-range');
        const phases = new Float32Array(2 * time.length), fluxes = new Float32Array(2 * time.length);
        let inView = 0, n = 0;
        for (let i = 0; i < time.length; i++) {
            if (time[i] < start || time[i] > end) {
                continue;
            }
            inView++;
            if (!period) {
                continue;
            }
            const cycles = (time[i] - bjd0) / period;
            const x = cycles - Math.round(cycles);
            phases[n] = x;
            fluxes[n++] = flux[i];
            if (Math.abs(x) > 0.4) {
                phases[n] = x - Math.sign(x);
                fluxes[n++] = flux[i];
            }
        }
        const [, opacity] = opacities.find(([points]) => inView >= points);
        model('phased-points').setv({fill_alpha: opacity, line_alpha: opacity});
        model('phased').data = {phase: phases.slice(0, n), flux: fluxes.slice(0, n)};

        const count = number => number.toLocaleString('en-US');
        if (!period) {
            note.textContent = `${count(time.length)} points`;
        } else if (inView === time.length) {
            note.textContent = `${count(time.length)} points, all phased; zoom in on the light curve to phase only a part of it`;
        } else {
            note.textContent = `${count(inView)} of ${count(time.length)} points phased: those in view`;
        }
    }

    function showLightCurve(buffer) {
        const n = buffer.byteLength / 12;  // see ApiLightCurveView for the format
        time = new Float64Array(buffer, 0, n);
        flux = new Float32Array(buffer, 8 * n, n);

        model('light-curve').data = {time, flux};
        first = time.reduce((least, value) => Math.min(least, value), Infinity);
        last = time.reduce((most, value) => Math.max(most, value), -Infinity);
        const margin = 0.02 * (last - first) || 1;
        setRange('time-range', first - margin, last + margin);
        const limits = fluxLimits();
        setRange('flux-range', ...limits);
        setRange('phased-flux-range', ...limits);
        if (period) {
            model('phase-title').text = `Signal ${signal}: period ${period.toFixed(6)} days`;
        }
        phase();
    }

    // Shows a periodogram, or none if there is no stored one:
    function showPeriodogram(periodogram) {
        const {period: periods, power} = periodogram ?? {period: [], power: []};
        const highest = power.reduce((highest, value) => Math.max(highest, value ?? 0), 0);
        model('periodogram').data = {period: periods, power};
        model('periodogram-title').text = highest > 0 ? 'Periodogram' : `There is no periodogram of the ${shown} light curve`;
        if (highest > 0) {
            setRange('period-range', 0, periods.reduce((longest, value) => Math.max(longest, value), 0));
            setRange('power-range', 1e-6 * highest, 2 * highest);
        }
        model('period-mark').setv({location: period ?? 0, visible: Boolean(period) && highest > 0});
    }

    async function load(url, provenance) {
        const response = await fetch(url.replace('PROVENANCE', encodeURIComponent(provenance)));
        if (!response.ok && response.status !== 404) {
            throw new Error(`${response.status} ${response.statusText}`);
        }
        return response.ok ? response : null;
    }

    // Shows another provenance; the plots keep what they show until it has loaded:
    async function show(provenance) {
        try {
            const [lightCurve, periodogram] = await Promise.all([
                load(config.lightcurve_url, provenance).then(response => response?.arrayBuffer()),
                load(config.periodogram_url, provenance).then(response => response?.json()),
            ]);
            if (select.value !== provenance) {
                return;  // switched again meanwhile
            }
            if (!lightCurve) {
                throw new Error('it is not there anymore');
            }
            if (shown !== null) {  // switched: the address follows, to share or reload
                history.replaceState(null, '', config.page_url.replace('PROVENANCE', provenance) + location.search);
            }
            shown = provenance;
            showLightCurve(lightCurve);
            showPeriodogram(periodogram);
        } catch (error) {
            console.error(error);
            if (select.value === provenance) {
                note.textContent = `The ${provenance} light curve could not be loaded: ${error.message}.`;
                if (shown === null) {
                    plots.hidden = true;
                } else {
                    select.value = shown;
                }
            }
            return;
        }
        // Bokeh sizes and paints the plots in the frames after they get their data:
        let frames = 4;
        requestAnimationFrame(function painted() {
            if (--frames) {
                requestAnimationFrame(painted);
            } else {
                plots.classList.remove('drawing');
            }
        });
    }

    function start() {
        // the plots' models exist once Bokeh has read them in, which it does after the page has loaded:
        if (!Bokeh.documents.length || !model('periodogram')) {
            setTimeout(start, 20);
            return;
        }
        // zooming and panning change the range several times per frame; phase once for each:
        let waiting = false;
        const rephase = () => {
            if (!waiting) {
                waiting = true;
                requestAnimationFrame(() => { waiting = false; phase(); });
            }
        };
        const range = model('time-range');
        range.properties.start.change.connect(rephase);
        range.properties.end.change.connect(rephase);

        select.addEventListener('change', () => show(select.value));
        document.getElementById('first-days').addEventListener('click', () => range.setv({start: first - 0.1, end: first + 10.1}));
        document.getElementById('all-days').addEventListener('click', () => range.setv({start: range.reset_start, end: range.reset_end}));
        show(select.value);
    }

    start();
})();
