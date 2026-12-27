// What the plots of the TIC page (lightcurves.js) and of the triage page (triage.js) have in
// common: how a light curve is read, how it is scaled, and how it is phased.

const Phasing = {
    // The light curve in what the server sends (see views.ApiLightCurveView):
    read(buffer) {
        const n = buffer.byteLength / 12;
        const time = new Float64Array(buffer, 0, n), flux = new Float32Array(buffer, 8 * n, n);
        return {
            time,
            flux,
            first: time.reduce((least, value) => Math.min(least, value), Infinity),
            last: time.reduce((most, value) => Math.max(most, value), -Infinity),
        };
    },

    // The lowest and the highest flux to show, with a margin. Eclipses can be a few points among many
    // thousands, so the lowest one is always in view; of the highest, one in 2000 may be out of it:
    fluxLimits({flux}) {
        const sorted = flux.filter(Number.isFinite).sort();
        const lowest = sorted[0], highest = sorted[Math.floor(0.9995 * (sorted.length - 1))];
        const margin = 0.08 * (highest - lowest) || 0.01;
        return [lowest - margin, highest + margin];
    },

    // Phases the points from `start` to `end`; a tenth of a cycle is repeated on either side. Without
    // a period, it only counts them:
    fold({time, flux}, {start, end}, {bjd0, period}) {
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
        return {inView, phase: phases.slice(0, n), flux: fluxes.slice(0, n)};
    },

    // Says how many of the points are phased:
    describe(inView, total, period) {
        const count = number => number.toLocaleString('en-US');
        if (!period) {
            return `${count(total)} points`;
        }
        if (inView === total) {
            return `${count(total)} points, all phased; zoom in on the light curve to phase only a part of it`;
        }
        return `${count(inView)} of ${count(total)} points phased: those in view`;
    },

    // Bokeh sizes and paints the plots in the frames after they get their data; this waits for that:
    async painted() {
        for (let frame = 0; frame < 4; frame++) {
            await new Promise(requestAnimationFrame);
        }
    },
};
