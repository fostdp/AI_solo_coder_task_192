(function () {
    'use strict';

    var N = 30;

    var GM = {};

    GM.Material = {
        rho: 2500,
        cp: 830,
        k: 1.1,
        alpha_th: 1.1 / (2500 * 830),
        E: 70e9,
        nu: 0.22,
        alpha_g: 9e-6,
        alpha_l: 30e-6,
        Tg: 823,
        C_stress_optic: 2.7e-12,
        T_ref: 293,
        get dAlpha() { return this.alpha_l - this.alpha_g; },
        get E_eff() { return this.E / (1 - this.nu); }
    };

    var _pow10cache = new Float64Array(300);
    for (var _pi = 0; _pi < 300; _pi++) {
        _pow10cache[_pi] = Math.pow(10, (_pi - 50) * 0.1);
    }

    function fastPow10(x) {
        if (x > 20) return 1e20;
        if (x < -5) return 1e-5;
        var idx = Math.round(x * 10 + 50);
        if (idx >= 0 && idx < 300) return _pow10cache[idx];
        return Math.pow(10, x);
    }

    GM.Thermal = {
        vft: function vft(T, T0, A, B) {
            if (T <= T0 + 1) return 1e20;
            return fastPow10(A + B / (T - T0));
        },

        vftStructural: function vftStructural(T, Tf, T0, A, B) {
            if (T <= T0 + 1 || Tf <= T0 + 1) return 1e20;
            var x = 0.5 * (1 / (T - T0) + 1 / (Tf - T0));
            return fastPow10(A + B * x);
        },

        viscosityTau: function viscosityTau(T) {
            return this.vft(T, 373, -18.5, 9000);
        },

        structuralTau: function structuralTau(T, Tf) {
            return this.vftStructural(T, Tf, 373, -17.0, 9000);
        },

        solve: function solve(T, dT_env, r, N, T_new) {
            T_new[0] = T[0] + dT_env;
            T_new[N - 1] = T[N - 1] + dT_env;
            for (var i = 1; i < N - 1; i++) {
                T_new[i] = T[i] + r * (T[i + 1] - 2 * T[i] + T[i - 1]);
            }
        }
    };

    GM.Structural = {
        fragility: 0.53,
        x_relax: 0.46,

        tauStructural: function tauStructural(T, Tf) {
            var tau_0 = GM.Thermal.structuralTau(T, Tf);
            return tau_0;
        },

        evolve: function evolve(T, Tf, dt, N) {
            for (var i = 0; i < N; i++) {
                var tau_s = this.tauStructural(T[i], Tf[i]);
                var rate = dt / tau_s;
                if (rate > 1) rate = 1;
                Tf[i] += rate * (T[i] - Tf[i]);
            }
        },

        freeStrain: function freeStrain(T, Tf, N, eps_free) {
            var alpha_g = GM.Material.alpha_g;
            var dAlpha = GM.Material.dAlpha;
            var T_ref = GM.Material.T_ref;
            var eps_avg = 0;
            for (var i = 0; i < N; i++) {
                eps_free[i] = alpha_g * (T[i] - T_ref) + dAlpha * (Tf[i] - T_ref);
                eps_avg += eps_free[i];
            }
            eps_avg /= N;
            return eps_avg;
        }
    };

    GM.Viscoelastic = {
        pronyTerms: [
            { wk: 0.55, tauK_ratio: 1.0 },
            { wk: 0.30, tauK_ratio: 5.0 },
            { wk: 0.15, tauK_ratio: 50.0 }
        ],

        _initialized: false,
        _stressK: null,

        initInternalState: function initInternalState(N) {
            var terms = this.pronyTerms;
            this._stressK = [];
            for (var k = 0; k < terms.length; k++) {
                this._stressK.push(new Float64Array(N));
            }
            this._initialized = true;
        },

        resetInternalState: function resetInternalState(N) {
            if (!this._initialized) {
                this.initInternalState(N);
                return;
            }
            for (var k = 0; k < this._stressK.length; k++) {
                for (var i = 0; i < N; i++) {
                    this._stressK[k][i] = 0;
                }
            }
        },

        evolve: function evolve(T, stress, eps_avg, eps_free, dt, N, sigma_el) {
            var E_eff = GM.Material.E_eff;
            var terms = this.pronyTerms;

            for (var i = 0; i < N; i++) {
                sigma_el[i] = E_eff * (eps_avg - eps_free[i]);
            }

            for (var i = 0; i < N; i++) {
                stress[i] = 0;
            }

            for (var k = 0; k < terms.length; k++) {
                var wk = terms[k].wk;
                var tau_ratio = terms[k].tauK_ratio;
                var stressK = this._stressK[k];

                for (var i = 0; i < N; i++) {
                    var tau_base = GM.Thermal.viscosityTau(T[i]);
                    var tau_k = tau_base * tau_ratio;
                    var rate = dt / tau_k;
                    if (rate > 1) rate = 1;
                    stressK[i] += rate * (wk * sigma_el[i] - stressK[i]);
                    stress[i] += stressK[i];
                }
            }
        },

        getRelaxationSpectrum: function getRelaxationSpectrum(T) {
            var tau_base = GM.Thermal.viscosityTau(T);
            var result = [];
            for (var k = 0; k < this.pronyTerms.length; k++) {
                result.push({
                    weight: this.pronyTerms[k].wk,
                    tau: tau_base * this.pronyTerms[k].tauK_ratio
                });
            }
            return result;
        }
    };

    GM.Diagnostics = {
        computeOPD: function computeOPD(stress, thickness, N) {
            var C = GM.Material.C_stress_optic;
            var layerThick = thickness / N;
            var opd = 0;
            for (var i = 0; i < N; i++) {
                opd += C * stress[i] * layerThick;
            }
            return opd * 1e9;
        },

        computeMaxStress: function computeMaxStress(stress, N) {
            var maxS = 0;
            for (var i = 0; i < N; i++) {
                if (Math.abs(stress[i]) > maxS) maxS = Math.abs(stress[i]);
            }
            return maxS / 1e6;
        },

        computeSurfaceStress: function computeSurfaceStress(stress, N) {
            return (stress[0] + stress[N - 1]) / 2 / 1e6;
        },

        computeCenterStress: function computeCenterStress(stress, N) {
            return stress[Math.floor(N / 2)] / 1e6;
        },

        computeStressGradient: function computeStressGradient(stress, thickness, N) {
            var surf = (stress[0] + stress[N - 1]) / 2;
            var center = stress[Math.floor(N / 2)];
            return Math.abs(center - surf) / (thickness / 2) / 1e6;
        },

        computeAvgTf: function computeAvgTf(Tf, N) {
            var sum = 0;
            for (var i = 0; i < N; i++) sum += Tf[i];
            return (sum / N) - 273;
        },

        computeTempGradient: function computeTempGradient(T, thickness, N) {
            var surf = (T[0] + T[N - 1]) / 2;
            var center = T[Math.floor(N / 2)];
            return Math.abs(center - surf) / (thickness / 2);
        },

        computeDominantRelaxTime: function computeDominantRelaxTime(T, N) {
            var sum = 0;
            for (var i = 0; i < N; i++) {
                sum += Math.log10(Math.max(GM.Thermal.viscosityTau(T[i]), 1e-5));
            }
            return fastPow10(sum / N);
        },

        computeStructuralRelaxTime: function computeStructuralRelaxTime(T, Tf, N) {
            var sum = 0;
            for (var i = 0; i < N; i++) {
                sum += Math.log10(Math.max(GM.Thermal.structuralTau(T[i], Tf[i]), 1e-5));
            }
            return fastPow10(sum / N);
        }
    };

    var sim = {
        N: N,
        T: null,
        Tf: null,
        stress: null,
        peakStress: 0,
        time: 0,
        running: false,
        paused: false,
        phase: 'ready',
        annealingTemp: 823,
        coolingRate: 10,
        holdingTime: 300,
        thickness: 0.01,
        simSpeed: 300,
        dx: 0,
        dt: 0,
        stepsPerFrame: 0,
        currentCoolingRate: 0,
        holdTimer: 0,
        maxHistoryLength: 500,
        history: [],
        dominantTau: 1e20,
        structuralTau: 1e20
    };

    var _buf_T_new = new Float64Array(N);
    var _buf_eps_free = new Float64Array(N);
    var _buf_sigma_el = new Float64Array(N);

    function initSim() {
        sim.N = N;
        sim.dx = sim.thickness / (sim.N - 1);
        sim.dt = 0.4 * sim.dx * sim.dx / GM.Material.alpha_th;
        sim.T = new Float64Array(sim.N);
        sim.Tf = new Float64Array(sim.N);
        sim.stress = new Float64Array(sim.N);
        _buf_T_new = new Float64Array(sim.N);
        _buf_eps_free = new Float64Array(sim.N);
        _buf_sigma_el = new Float64Array(sim.N);
        sim.time = 0;
        sim.holdTimer = 0;
        sim.phase = 'heating';
        sim.history = [];
        sim.peakStress = 0;
        sim.dominantTau = 1e20;
        sim.structuralTau = 1e20;
        for (var i = 0; i < sim.N; i++) {
            sim.T[i] = GM.Material.T_ref;
            sim.Tf[i] = GM.Material.T_ref;
            sim.stress[i] = 0;
        }
        GM.Viscoelastic.resetInternalState(sim.N);
    }

    var _r_cached = 0;

    function simStep() {
        if (!sim.running || sim.paused) return;

        var stepsThisFrame = Math.min(sim.simSpeed, 5000);
        var coolRateKperS = (sim.coolingRate / 60);
        _r_cached = GM.Material.alpha_th * sim.dt / (sim.dx * sim.dx);

        for (var s = 0; s < stepsThisFrame; s++) {
            var dT_env = 0;

            if (sim.phase === 'heating') {
                var surfT = (sim.T[0] + sim.T[sim.N - 1]) / 2;
                if (surfT < sim.annealingTemp - 5) {
                    dT_env = 20 * sim.dt;
                } else {
                    sim.phase = 'holding';
                    sim.holdTimer = 0;
                    for (var i = 0; i < sim.N; i++) sim.T[i] = sim.annealingTemp;
                    for (var i = 0; i < sim.N; i++) {
                        if (sim.Tf[i] < sim.annealingTemp) sim.Tf[i] = sim.annealingTemp - 30;
                    }
                }
            } else if (sim.phase === 'holding') {
                sim.holdTimer += sim.dt;
                for (var i = 0; i < sim.N; i++) sim.T[i] = sim.annealingTemp;
                if (sim.holdTimer >= sim.holdingTime) {
                    sim.phase = 'cooling';
                    for (var i = 0; i < sim.N; i++) sim.T[i] = sim.annealingTemp;
                }
            } else if (sim.phase === 'cooling') {
                var surfT = (sim.T[0] + sim.T[sim.N - 1]) / 2;
                if (surfT > GM.Material.T_ref + 1) {
                    dT_env = -coolRateKperS * sim.dt;
                } else {
                    sim.phase = 'done';
                    sim.running = false;
                    break;
                }
            }

            if (sim.phase === 'cooling' || sim.phase === 'heating') {
                GM.Thermal.solve(sim.T, dT_env, _r_cached, sim.N, _buf_T_new);
                var tmp = sim.T; sim.T = _buf_T_new; _buf_T_new = tmp;
                GM.Structural.evolve(sim.T, sim.Tf, sim.dt, sim.N);
                var eps_avg = GM.Structural.freeStrain(sim.T, sim.Tf, sim.N, _buf_eps_free);
                GM.Viscoelastic.evolve(sim.T, sim.stress, eps_avg, _buf_eps_free, sim.dt, sim.N, _buf_sigma_el);
            } else if (sim.phase === 'holding') {
                GM.Structural.evolve(sim.T, sim.Tf, sim.dt, sim.N);
                var eps_avg = GM.Structural.freeStrain(sim.T, sim.Tf, sim.N, _buf_eps_free);
                GM.Viscoelastic.evolve(sim.T, sim.stress, eps_avg, _buf_eps_free, sim.dt, sim.N, _buf_sigma_el);
            }

            var curMax = GM.Diagnostics.computeMaxStress(sim.stress, sim.N);
            if (curMax > sim.peakStress) sim.peakStress = curMax;

            sim.time += sim.dt;
        }

        sim.dominantTau = GM.Diagnostics.computeDominantRelaxTime(sim.T, sim.N);
        sim.structuralTau = GM.Diagnostics.computeStructuralRelaxTime(sim.T, sim.Tf, sim.N);

        recordHistory();
    }

    function recordHistory() {
        var surfT = (sim.T[0] + sim.T[sim.N - 1]) / 2;
        var centerT = sim.T[Math.floor(sim.N / 2)];
        var maxS = GM.Diagnostics.computeMaxStress(sim.stress, sim.N);
        var opd = GM.Diagnostics.computeOPD(sim.stress, sim.thickness, sim.N);

        sim.history.push({
            time: sim.time,
            surfT: surfT,
            centerT: centerT,
            maxStress: maxS,
            opd: opd
        });

        if (sim.history.length > sim.maxHistoryLength) {
            sim.history.shift();
        }
    }

    function tempToColor(T, T_min, T_max) {
        if (T_max <= T_min) T_max = T_min + 1;
        var t = (T - T_min) / (T_max - T_min);
        t = Math.max(0, Math.min(1, t));
        var r, g, b;
        if (t < 0.25) {
            var s = t / 0.25;
            r = 0; g = Math.floor(50 + 180 * s); b = Math.floor(100 + 155 * s);
        } else if (t < 0.5) {
            var s = (t - 0.25) / 0.25;
            r = 0; g = Math.floor(230 + 25 * s); b = Math.floor(255 - 200 * s);
        } else if (t < 0.75) {
            var s = (t - 0.5) / 0.25;
            r = Math.floor(255 * s); g = 255; b = Math.floor(55 - 55 * s);
        } else {
            var s = (t - 0.75) / 0.25;
            r = 255; g = Math.floor(255 - 200 * s); b = 0;
        }
        return 'rgb(' + r + ',' + g + ',' + b + ')';
    }

    function tempToColorRGB(T, T_min, T_max) {
        if (T_max <= T_min) T_max = T_min + 1;
        var t = (T - T_min) / (T_max - T_min);
        t = Math.max(0, Math.min(1, t));
        var r, g, b;
        if (t < 0.25) {
            var s = t / 0.25;
            r = 0; g = Math.floor(50 + 180 * s); b = Math.floor(100 + 155 * s);
        } else if (t < 0.5) {
            var s = (t - 0.25) / 0.25;
            r = 0; g = Math.floor(230 + 25 * s); b = Math.floor(255 - 200 * s);
        } else if (t < 0.75) {
            var s = (t - 0.5) / 0.25;
            r = Math.floor(255 * s); g = 255; b = Math.floor(55 - 55 * s);
        } else {
            var s = (t - 0.75) / 0.25;
            r = 255; g = Math.floor(255 - 200 * s); b = 0;
        }
        return { r: r, g: g, b: b };
    }

    function stressToColor(sigma, maxSigma) {
        if (maxSigma < 1e3) maxSigma = 1e6;
        var t = sigma / maxSigma;
        t = Math.max(-1, Math.min(1, t));
        var r, g, b;
        if (t < 0) {
            var s = -t;
            r = Math.floor(30 * (1 - s));
            g = Math.floor(80 + 120 * s);
            b = Math.floor(150 + 105 * s);
        } else {
            var s = t;
            r = Math.floor(150 + 105 * s);
            g = Math.floor(80 - 50 * s);
            b = Math.floor(30 * (1 - s));
        }
        return 'rgb(' + r + ',' + g + ',' + b + ')';
    }

    function stressToColorRGB(sigma, maxSigma) {
        if (maxSigma < 1e3) maxSigma = 1e6;
        var t = sigma / maxSigma;
        t = Math.max(-1, Math.min(1, t));
        var r, g, b;
        if (t < 0) {
            var s = -t;
            r = Math.floor(30 * (1 - s));
            g = Math.floor(80 + 120 * s);
            b = Math.floor(150 + 105 * s);
        } else {
            var s = t;
            r = Math.floor(150 + 105 * s);
            g = Math.floor(80 - 50 * s);
            b = Math.floor(30 * (1 - s));
        }
        return { r: r, g: g, b: b };
    }

    function interpolateColor(c1, c2, t) {
        return {
            r: Math.floor(c1.r + (c2.r - c1.r) * t),
            g: Math.floor(c1.g + (c2.g - c1.g) * t),
            b: Math.floor(c1.b + (c2.b - c1.b) * t)
        };
    }

    function wavelengthToRGB(wavelength) {
        var r, g, b;
        if (wavelength >= 380 && wavelength < 440) {
            r = -(wavelength - 440) / (440 - 380); g = 0; b = 1;
        } else if (wavelength >= 440 && wavelength < 490) {
            r = 0; g = (wavelength - 440) / (490 - 440); b = 1;
        } else if (wavelength >= 490 && wavelength < 510) {
            r = 0; g = 1; b = -(wavelength - 510) / (510 - 490);
        } else if (wavelength >= 510 && wavelength < 580) {
            r = (wavelength - 510) / (580 - 510); g = 1; b = 0;
        } else if (wavelength >= 580 && wavelength < 645) {
            r = 1; g = -(wavelength - 645) / (645 - 580); b = 0;
        } else if (wavelength >= 645 && wavelength <= 780) {
            r = 1; g = 0; b = 0;
        } else {
            r = 0; g = 0; b = 0;
        }
        var factor;
        if (wavelength >= 380 && wavelength < 420) {
            factor = 0.3 + 0.7 * (wavelength - 380) / (420 - 380);
        } else if (wavelength >= 420 && wavelength <= 700) {
            factor = 1.0;
        } else if (wavelength > 700 && wavelength <= 780) {
            factor = 0.3 + 0.7 * (780 - wavelength) / (780 - 700);
        } else {
            factor = 0;
        }
        r = Math.round(255 * r * factor);
        g = Math.round(255 * g * factor);
        b = Math.round(255 * b * factor);
        return { r: r, g: g, b: b };
    }

    function retardationColor(retardation_nm) {
        var wavelengths = [440, 490, 530, 570, 610, 660];
        var r = 0, g = 0, b = 0;
        for (var wi = 0; wi < wavelengths.length; wi++) {
            var lambda = wavelengths[wi];
            var delta = retardation_nm / (lambda * 0.001);
            var intensity = Math.sin(Math.PI * delta);
            intensity = intensity * intensity;
            var c = wavelengthToRGB(lambda);
            r += c.r * intensity / wavelengths.length;
            g += c.g * intensity / wavelengths.length;
            b += c.b * intensity / wavelengths.length;
        }
        r = Math.min(255, Math.max(0, Math.round(r * 2.5)));
        g = Math.min(255, Math.max(0, Math.round(g * 2.5)));
        b = Math.min(255, Math.max(0, Math.round(b * 2.5)));
        return 'rgb(' + r + ',' + g + ',' + b + ')';
    }

    var tempCanvas, tempCtx;
    var stressCanvas, stressCtx;
    var birefCanvas, birefCtx;

    function initCanvases() {
        tempCanvas = document.getElementById('tempCanvas');
        tempCtx = tempCanvas.getContext('2d');
        stressCanvas = document.getElementById('stressCanvas');
        stressCtx = stressCanvas.getContext('2d');
        birefCanvas = document.getElementById('birefCanvas');
        birefCtx = birefCanvas.getContext('2d');
        updateColorBars();
    }

    function updateColorBars() {
        var tempBar = document.getElementById('tempColorBar');
        tempBar.style.background = 'linear-gradient(to right, rgb(0,50,100), rgb(0,180,255), rgb(0,255,55), rgb(255,255,0), rgb(255,55,0))';
        var stressBar = document.getElementById('stressColorBar');
        stressBar.style.background = 'linear-gradient(to right, rgb(30,80,255), rgb(30,80,150), rgb(30,30,30), rgb(150,30,30), rgb(255,30,30))';
    }

    function renderTempField() {
        var ctx = tempCtx;
        var W = tempCanvas.width;
        var H = tempCanvas.height;
        ctx.fillStyle = '#000';
        ctx.fillRect(0, 0, W, H);
        var margin = { top: 40, bottom: 50, left: 70, right: 100 };
        var plotW = W - margin.left - margin.right;
        var plotH = H - margin.top - margin.bottom;
        var T_min = 293;
        var T_max = Math.max(sim.annealingTemp + 50, 900);
        var plateX = margin.left;
        var plateY = margin.top;
        var plateW = plotW;
        var plateH = plotH;

        var imgData = ctx.createImageData(plateW, plateH);
        var data = imgData.data;
        for (var py = 0; py < plateH; py++) {
            var frac = py / (plateH - 1);
            var exactI = frac * (sim.N - 1);
            var i0 = Math.floor(exactI);
            var i1 = Math.min(i0 + 1, sim.N - 1);
            var t = exactI - i0;
            var T0 = sim.T[i0];
            var T1 = sim.T[i1];
            var T_interp = T0 + (T1 - T0) * t;
            var c = tempToColorRGB(T_interp, T_min, T_max);
            for (var px = 0; px < plateW; px++) {
                var idx = (py * plateW + px) * 4;
                var shade = 0.85 + 0.15 * Math.sin(px / plateW * Math.PI);
                data[idx] = Math.min(255, Math.floor(c.r * shade));
                data[idx + 1] = Math.min(255, Math.floor(c.g * shade));
                data[idx + 2] = Math.min(255, Math.floor(c.b * shade));
                data[idx + 3] = 255;
            }
        }
        ctx.putImageData(imgData, plateX, plateY);

        var contourLevels = [0.2, 0.4, 0.6, 0.8];
        ctx.strokeStyle = 'rgba(255,255,255,0.25)';
        ctx.lineWidth = 0.5;
        for (var cl = 0; cl < contourLevels.length; cl++) {
            var levelT = T_min + (T_max - T_min) * contourLevels[cl];
            ctx.beginPath();
            var started = false;
            for (var i = 0; i < sim.N - 1; i++) {
                var T0 = sim.T[i];
                var T1 = sim.T[i + 1];
                if ((T0 - levelT) * (T1 - levelT) < 0) {
                    var t_cross = (levelT - T0) / (T1 - T0);
                    var x_cross = plateX + ((i + t_cross) / (sim.N - 1)) * plateW;
                    var y_cross = plateY + ((i + t_cross) / (sim.N - 1)) * plateH;
                    if (!started) {
                        ctx.moveTo(plateX, y_cross);
                        started = true;
                    }
                    ctx.lineTo(plateX + plateW, y_cross);
                }
            }
            ctx.stroke();
        }

        var edgeGrad = ctx.createLinearGradient(plateX, plateY, plateX, plateY + plateH);
        edgeGrad.addColorStop(0, 'rgba(255,255,255,0.08)');
        edgeGrad.addColorStop(0.5, 'rgba(0,0,0,0)');
        edgeGrad.addColorStop(1, 'rgba(0,0,0,0.15)');
        ctx.fillStyle = edgeGrad;
        ctx.fillRect(plateX, plateY, plateW, plateH);

        ctx.strokeStyle = 'rgba(255,255,255,0.3)';
        ctx.lineWidth = 1;
        ctx.strokeRect(plateX, plateY, plateW, plateH);
        ctx.lineWidth = 2;
        ctx.strokeStyle = '#06b6d4';
        ctx.beginPath();
        for (var i = 0; i < sim.N; i++) {
            var x = plateX + (i / (sim.N - 1)) * plateW;
            var y = plateY + plateH - ((sim.T[i] - T_min) / (T_max - T_min)) * plateH;
            if (i === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
        }
        ctx.stroke();
        ctx.lineWidth = 2;
        ctx.strokeStyle = '#f59e0b';
        ctx.setLineDash([5, 3]);
        ctx.beginPath();
        for (var i = 0; i < sim.N; i++) {
            var x = plateX + (i / (sim.N - 1)) * plateW;
            var y = plateY + plateH - ((sim.Tf[i] - T_min) / (T_max - T_min)) * plateH;
            if (i === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
        }
        ctx.stroke();
        ctx.setLineDash([]);
        ctx.fillStyle = '#aaa';
        ctx.font = '11px monospace';
        ctx.textAlign = 'center';
        ctx.fillText('表面', plateX + 15, plateY + plateH + 18);
        ctx.fillText('中心', plateX + plateW / 2, plateY + plateH + 18);
        ctx.fillText('表面', plateX + plateW - 15, plateY + plateH + 18);
        ctx.fillText('厚度方向位置', plateX + plateW / 2, plateY + plateH + 35);
        ctx.textAlign = 'right';
        var nTicks = 5;
        for (var t = 0; t <= nTicks; t++) {
            var T_val = T_min + (T_max - T_min) * t / nTicks;
            var y = plateY + plateH - (t / nTicks) * plateH;
            ctx.fillText(Math.round(T_val - 273) + '°C', plateX - 5, y + 4);
            ctx.strokeStyle = 'rgba(255,255,255,0.1)';
            ctx.lineWidth = 0.5;
            ctx.beginPath();
            ctx.moveTo(plateX, y);
            ctx.lineTo(plateX + plateW, y);
            ctx.stroke();
        }
        var legendX = W - margin.right + 10;
        var legendY = margin.top;
        ctx.font = '10px monospace';
        ctx.textAlign = 'left';
        ctx.fillStyle = '#06b6d4';
        ctx.fillRect(legendX, legendY, 14, 3);
        ctx.fillText('T(x)', legendX + 18, legendY + 5);
        ctx.fillStyle = '#f59e0b';
        ctx.setLineDash([3, 2]);
        ctx.strokeStyle = '#f59e0b';
        ctx.beginPath();
        ctx.moveTo(legendX, legendY + 18);
        ctx.lineTo(legendX + 14, legendY + 18);
        ctx.stroke();
        ctx.setLineDash([]);
        ctx.fillText('Tf(x)', legendX + 18, legendY + 22);
        ctx.font = '12px monospace';
        ctx.fillStyle = '#06b6d4';
        ctx.fillText('温度场分布', margin.left, margin.top - 12);
    }

    function renderStressField() {
        var ctx = stressCtx;
        var W = stressCanvas.width;
        var H = stressCanvas.height;
        ctx.fillStyle = '#000';
        ctx.fillRect(0, 0, W, H);
        var margin = { top: 40, bottom: 50, left: 70, right: 100 };
        var plotW = W - margin.left - margin.right;
        var plotH = H - margin.top - margin.bottom;
        var maxStress = 0;
        for (var i = 0; i < sim.N; i++) {
            if (Math.abs(sim.stress[i]) > maxStress) maxStress = Math.abs(sim.stress[i]);
        }
        maxStress = Math.max(maxStress, 1e5);
        var maxStressMPa = maxStress / 1e6;
        var plateX = margin.left;
        var plateY = margin.top;
        var plateW = plotW;
        var plateH = plotH;

        var imgData = ctx.createImageData(plateW, plateH);
        var data = imgData.data;
        for (var py = 0; py < plateH; py++) {
            var frac = py / (plateH - 1);
            var exactI = frac * (sim.N - 1);
            var i0 = Math.floor(exactI);
            var i1 = Math.min(i0 + 1, sim.N - 1);
            var t = exactI - i0;
            var s0 = sim.stress[i0];
            var s1 = sim.stress[i1];
            var s_interp = s0 + (s1 - s0) * t;
            var c = stressToColorRGB(s_interp, maxStress);
            for (var px = 0; px < plateW; px++) {
                var idx = (py * plateW + px) * 4;
                var xFrac = px / plateW;
                var shade = 0.82 + 0.18 * Math.sin(xFrac * Math.PI);
                var depthShade = 1.0 - 0.12 * Math.abs(frac - 0.5) * 2;
                var totalShade = shade * depthShade;
                data[idx] = Math.min(255, Math.floor(c.r * totalShade));
                data[idx + 1] = Math.min(255, Math.floor(c.g * totalShade));
                data[idx + 2] = Math.min(255, Math.floor(c.b * totalShade));
                data[idx + 3] = 255;
            }
        }
        ctx.putImageData(imgData, plateX, plateY);

        var stressLevels = [-0.75, -0.5, -0.25, 0.25, 0.5, 0.75];
        for (var sl = 0; sl < stressLevels.length; sl++) {
            var levelS = maxStress * stressLevels[sl];
            ctx.strokeStyle = levelS < 0 ? 'rgba(100,180,255,0.3)' : 'rgba(255,120,120,0.3)';
            ctx.lineWidth = 0.8;
            ctx.beginPath();
            var started = false;
            for (var i = 0; i < sim.N - 1; i++) {
                var s0 = sim.stress[i];
                var s1 = sim.stress[i + 1];
                if ((s0 - levelS) * (s1 - levelS) < 0) {
                    var t_cross = (levelS - s0) / (s1 - s0);
                    var x_cross = plateX + ((i + t_cross) / (sim.N - 1)) * plateW;
                    var y_cross = plateY + ((i + t_cross) / (sim.N - 1)) * plateH;
                    if (!started) {
                        ctx.moveTo(plateX, y_cross);
                        started = true;
                    }
                    ctx.lineTo(plateX + plateW, y_cross);
                }
            }
            ctx.stroke();
        }

        var glareGrad = ctx.createRadialGradient(
            plateX + plateW * 0.3, plateY + plateH * 0.2, 0,
            plateX + plateW * 0.3, plateY + plateH * 0.2, plateW * 0.6
        );
        glareGrad.addColorStop(0, 'rgba(255,255,255,0.12)');
        glareGrad.addColorStop(1, 'rgba(255,255,255,0)');
        ctx.fillStyle = glareGrad;
        ctx.fillRect(plateX, plateY, plateW, plateH);

        ctx.strokeStyle = 'rgba(255,255,255,0.3)';
        ctx.lineWidth = 1;
        ctx.strokeRect(plateX, plateY, plateW, plateH);
        ctx.lineWidth = 2.5;
        ctx.strokeStyle = '#ef4444';
        ctx.beginPath();
        for (var i = 0; i < sim.N; i++) {
            var x = plateX + (i / (sim.N - 1)) * plotW;
            var y = plateY + plateH / 2 - (sim.stress[i] / maxStress) * (plateH / 2) * 0.85;
            if (i === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
        }
        ctx.stroke();
        var zeroY = plateY + plateH / 2;
        ctx.strokeStyle = 'rgba(255,255,255,0.3)';
        ctx.lineWidth = 1;
        ctx.setLineDash([5, 5]);
        ctx.beginPath();
        ctx.moveTo(plateX, zeroY);
        ctx.lineTo(plateX + plotW, zeroY);
        ctx.stroke();
        ctx.setLineDash([]);
        ctx.fillStyle = '#aaa';
        ctx.font = '11px monospace';
        ctx.textAlign = 'center';
        ctx.fillText('表面', plateX + 15, plateY + plateH + 18);
        ctx.fillText('中心', plateX + plotW / 2, plateY + plateH + 18);
        ctx.fillText('表面', plateX + plotW - 15, plateY + plateH + 18);
        ctx.fillText('厚度方向位置', plateX + plotW / 2, plateY + plateH + 35);
        ctx.textAlign = 'right';
        var nTicks = 4;
        for (var t = 0; t <= nTicks * 2; t++) {
            var sVal = -maxStressMPa + (2 * maxStressMPa) * t / (nTicks * 2);
            var y = plateY + plateH - (t / (nTicks * 2)) * plateH;
            ctx.fillStyle = '#aaa';
            ctx.fillText(sVal.toFixed(1), plateX - 5, y + 4);
            ctx.strokeStyle = 'rgba(255,255,255,0.05)';
            ctx.lineWidth = 0.5;
            ctx.beginPath();
            ctx.moveTo(plateX, y);
            ctx.lineTo(plateX + plotW, y);
            ctx.stroke();
        }
        ctx.fillStyle = '#888';
        ctx.font = '10px monospace';
        ctx.textAlign = 'right';
        ctx.fillText('MPa', plateX - 5, margin.top - 5);
        var legendX = W - margin.right + 10;
        var legendY = margin.top;
        ctx.font = '10px monospace';
        ctx.textAlign = 'left';
        ctx.fillStyle = '#ef4444';
        ctx.fillRect(legendX, legendY, 14, 3);
        ctx.fillText('σ(x)', legendX + 18, legendY + 5);
        ctx.fillStyle = 'rgba(30,80,255,0.8)';
        ctx.fillRect(legendX, legendY + 16, 8, 8);
        ctx.fillStyle = '#aaa';
        ctx.fillText('压', legendX + 18, legendY + 24);
        ctx.fillStyle = 'rgba(255,30,30,0.8)';
        ctx.fillRect(legendX, legendY + 30, 8, 8);
        ctx.fillStyle = '#aaa';
        ctx.fillText('拉', legendX + 18, legendY + 38);
        ctx.font = '12px monospace';
        ctx.fillStyle = '#ef4444';
        ctx.fillText('应力分布', margin.left, margin.top - 12);
    }

    function renderBirefringenceSimple() {
        var ctx = birefCtx;
        var W = birefCanvas.width;
        var H = birefCanvas.height;
        ctx.fillStyle = '#0a0a0a';
        ctx.fillRect(0, 0, W, H);
        var margin = { top: 25, bottom: 25, left: 30, right: 30 };
        var plateW = W - margin.left - margin.right;
        var plateH = H - margin.top - margin.bottom;
        var plateX = margin.left;
        var plateY = margin.top;
        var C = GM.Material.C_stress_optic;

        var imgData = ctx.createImageData(plateW, plateH);
        var data = imgData.data;
        for (var py = 0; py < plateH; py++) {
            var frac = py / (plateH - 1);
            var exactI = frac * (sim.N - 1);
            var i0 = Math.floor(exactI);
            var i1 = Math.min(i0 + 1, sim.N - 1);
            var t = exactI - i0;
            var s0 = Math.abs(sim.stress[i0]);
            var s1 = Math.abs(sim.stress[i1]);
            var s_interp = s0 + (s1 - s0) * t;
            var layerThick = sim.thickness / sim.N;
            var retardation_nm = Math.abs(C * s_interp * layerThick) * 1e9;
            var c = wavelengthToRGB_interference(retardation_nm);
            for (var px = 0; px < plateW; px++) {
                var idx = (py * plateW + px) * 4;
                var xFrac = px / plateW;
                var polarShade = 0.75 + 0.25 * Math.abs(Math.sin(2 * xFrac * Math.PI + Math.PI / 4));
                data[idx] = Math.min(255, Math.floor(c.r * polarShade));
                data[idx + 1] = Math.min(255, Math.floor(c.g * polarShade));
                data[idx + 2] = Math.min(255, Math.floor(c.b * polarShade));
                data[idx + 3] = 255;
            }
        }
        ctx.putImageData(imgData, plateX, plateY);

        var scratchGrad = ctx.createLinearGradient(plateX, plateY, plateX + plateW, plateY + plateH);
        scratchGrad.addColorStop(0, 'rgba(255,255,255,0.03)');
        scratchGrad.addColorStop(0.5, 'rgba(0,0,0,0)');
        scratchGrad.addColorStop(1, 'rgba(0,0,0,0.05)');
        ctx.fillStyle = scratchGrad;
        ctx.fillRect(plateX, plateY, plateW, plateH);

        var edgeGrad = ctx.createLinearGradient(plateX, 0, plateX + plateW, 0);
        edgeGrad.addColorStop(0, 'rgba(0,0,0,0.7)');
        edgeGrad.addColorStop(0.15, 'rgba(0,0,0,0.1)');
        edgeGrad.addColorStop(0.5, 'rgba(0,0,0,0)');
        edgeGrad.addColorStop(0.85, 'rgba(0,0,0,0.1)');
        edgeGrad.addColorStop(1, 'rgba(0,0,0,0.7)');
        ctx.fillStyle = edgeGrad;
        ctx.fillRect(plateX, plateY, plateW, plateH);
        ctx.strokeStyle = 'rgba(255,255,255,0.4)';
        ctx.lineWidth = 1;
        ctx.strokeRect(plateX, plateY, plateW, plateH);
        ctx.fillStyle = '#888';
        ctx.font = '10px monospace';
        ctx.textAlign = 'center';
        ctx.fillText('表面', plateX + 15, plateY + plateH + 14);
        ctx.fillText('中心', plateX + plateW / 2, plateY + plateH + 14);
        ctx.fillText('表面', plateX + plateW - 15, plateY + plateH + 14);
        var opd = GM.Diagnostics.computeOPD(sim.stress, sim.thickness, sim.N);
        ctx.fillStyle = '#fff';
        ctx.font = '11px monospace';
        ctx.textAlign = 'left';
        ctx.fillText('总光程差 Δ = ' + opd.toFixed(1) + ' nm', plateX + 5, plateY - 6);
        ctx.textAlign = 'right';
        ctx.fillText('正交偏光镜', plateX + plateW, plateY - 6);
    }

    function wavelengthToRGB_interference(retardation_nm) {
        var wavelengths = [400, 450, 500, 550, 600, 650, 700];
        var weights = [0.2, 0.25, 0.3, 0.35, 0.3, 0.25, 0.2];
        var r = 0, g = 0, b = 0;
        var totalWeight = 0;
        for (var wi = 0; wi < wavelengths.length; wi++) {
            var lambda = wavelengths[wi];
            var delta = retardation_nm / lambda;
            var intensity = Math.sin(Math.PI * delta);
            intensity = intensity * intensity * weights[wi];
            var c = wavelengthToRGB(lambda);
            r += c.r * intensity;
            g += c.g * intensity;
            b += c.b * intensity;
            totalWeight += weights[wi];
        }
        var factor = 2.8 / totalWeight;
        r = Math.min(255, Math.max(0, Math.floor(r * factor)));
        g = Math.min(255, Math.max(0, Math.floor(g * factor)));
        b = Math.min(255, Math.max(0, Math.floor(b * factor)));
        return { r: r, g: g, b: b };
    }

    function formatTau(tau) {
        if (tau >= 1e15) return '> 1e15 s (冻结)';
        if (tau >= 1e6) return (tau / 1e6).toFixed(1) + ' Ms';
        if (tau >= 1e3) return (tau / 1e3).toFixed(1) + ' ks';
        if (tau >= 1) return tau.toFixed(1) + ' s';
        if (tau >= 1e-3) return (tau * 1e3).toFixed(1) + ' ms';
        return tau.toExponential(1) + ' s';
    }

    function updateStatus() {
        if (!sim.T) return;
        var surfT = (sim.T[0] + sim.T[sim.N - 1]) / 2;
        var centerT = sim.T[Math.floor(sim.N / 2)];
        var maxS = GM.Diagnostics.computeMaxStress(sim.stress, sim.N);
        var opd = GM.Diagnostics.computeOPD(sim.stress, sim.thickness, sim.N);
        var surfStress = GM.Diagnostics.computeSurfaceStress(sim.stress, sim.N);
        var centerStress = GM.Diagnostics.computeCenterStress(sim.stress, sim.N);
        var stressGrad = GM.Diagnostics.computeStressGradient(sim.stress, sim.thickness, sim.N);
        var tempGrad = GM.Diagnostics.computeTempGradient(sim.T, sim.thickness, sim.N);
        var avgTf = GM.Diagnostics.computeAvgTf(sim.Tf, sim.N);

        document.getElementById('statusTime').textContent = sim.time.toFixed(1) + ' s';
        document.getElementById('statusSurfT').textContent = (surfT - 273).toFixed(1) + ' °C';
        document.getElementById('statusCenterT').textContent = (centerT - 273).toFixed(1) + ' °C';
        document.getElementById('statusTempGrad').textContent = (tempGrad / 1000).toFixed(2) + ' °C/mm';
        document.getElementById('statusAvgTf').textContent = avgTf.toFixed(1) + ' °C';
        document.getElementById('statusMaxStress').textContent = maxS.toFixed(2) + ' MPa';
        document.getElementById('statusSurfStress').textContent = surfStress.toFixed(2) + ' MPa';
        document.getElementById('statusCenterStress').textContent = centerStress.toFixed(2) + ' MPa';
        document.getElementById('statusStressGrad').textContent = (stressGrad / 1000).toFixed(3) + ' MPa/mm';
        document.getElementById('statusOPD').textContent = opd.toFixed(1) + ' nm';

        var elPeak = document.getElementById('statusPeakStress');
        if (elPeak) elPeak.textContent = sim.peakStress.toFixed(2) + ' MPa';

        var elTau = document.getElementById('statusRelaxTau');
        if (elTau) elTau.textContent = formatTau(sim.dominantTau);

        var elTauS = document.getElementById('statusStructTau');
        if (elTauS) elTauS.textContent = formatTau(sim.structuralTau);

        var phaseMap = {
            'ready': '就绪',
            'heating': '加热中',
            'holding': '保温中',
            'cooling': '冷却中',
            'done': '完成'
        };
        document.getElementById('statusPhase').textContent = phaseMap[sim.phase] || sim.phase;
    }

    function render() {
        if (!sim.T) return;
        renderTempField();
        renderStressField();
        renderBirefringenceSimple();
        updateStatus();
    }

    var animId = null;
    var frameCount = 0;

    function animLoop() {
        if (!sim.running || sim.paused) return;
        for (var batch = 0; batch < 5; batch++) {
            simStep();
            if (!sim.running) break;
        }
        frameCount++;
        render();
        if (sim.running && !sim.paused) {
            animId = setTimeout(animLoop, 16);
        } else {
            document.getElementById('btnStart').disabled = false;
            document.getElementById('btnPause').disabled = true;
            document.getElementById('btnStart').textContent = '▶ 开始';
            setControlsDisabled(false);
        }
    }

    function startAnim() {
        if (animId) return;
        animId = setTimeout(animLoop, 0);
    }

    function stopAnim() {
        if (animId) {
            clearTimeout(animId);
            animId = null;
        }
    }

    function bindControls() {
        document.getElementById('annealingTemp').addEventListener('input', function () {
            var val = parseInt(this.value);
            document.getElementById('annealingTempVal').textContent = val;
            sim.annealingTemp = val + 273;
        });
        document.getElementById('coolingRate').addEventListener('input', function () {
            var val = parseFloat(this.value);
            document.getElementById('coolingRateVal').textContent = val.toFixed(1);
            sim.coolingRate = val;
        });
        document.getElementById('holdingTime').addEventListener('input', function () {
            var val = parseInt(this.value);
            document.getElementById('holdingTimeVal').textContent = val;
            sim.holdingTime = val;
        });
        document.getElementById('glassThickness').addEventListener('input', function () {
            var val = parseInt(this.value);
            document.getElementById('glassThicknessVal').textContent = val;
            sim.thickness = val / 1000;
        });
        document.getElementById('simSpeed').addEventListener('input', function () {
            var val = parseInt(this.value);
            document.getElementById('simSpeedVal').textContent = val;
            sim.simSpeed = val;
        });
        document.getElementById('btnStart').addEventListener('click', function () {
            if (sim.running && sim.paused) {
                sim.paused = false;
                document.getElementById('btnStart').disabled = true;
                document.getElementById('btnPause').disabled = false;
                return;
            }
            if (!sim.running) {
                initSim();
                sim.running = true;
                sim.paused = false;
                document.getElementById('btnStart').disabled = true;
                document.getElementById('btnPause').disabled = false;
                setControlsDisabled(true);
                startAnim();
            }
        });
        document.getElementById('btnPause').addEventListener('click', function () {
            if (sim.running && !sim.paused) {
                sim.paused = true;
                document.getElementById('btnStart').disabled = false;
                document.getElementById('btnPause').disabled = true;
                document.getElementById('btnStart').textContent = '▶ 继续';
            }
        });
        document.getElementById('btnReset').addEventListener('click', function () {
            stopAnim();
            sim.running = false;
            sim.paused = false;
            sim.phase = 'ready';
            sim.time = 0;
            sim.history = [];
            initSim();
            document.getElementById('btnStart').disabled = false;
            document.getElementById('btnPause').disabled = true;
            document.getElementById('btnStart').textContent = '▶ 开始';
            setControlsDisabled(false);
            render();
        });
        document.getElementById('btnSave').addEventListener('click', function () {
            document.getElementById('saveModal').classList.add('active');
            document.getElementById('saveName').value = '退火模拟 ' + new Date().toLocaleString('zh-CN');
        });
        document.getElementById('saveModalClose').addEventListener('click', function () {
            document.getElementById('saveModal').classList.remove('active');
        });
        document.getElementById('btnSaveConfirm').addEventListener('click', function () {
            saveSnapshot();
            document.getElementById('saveModal').classList.remove('active');
        });
        document.getElementById('btnLoad').addEventListener('click', function () {
            loadRecords();
            document.getElementById('loadModal').classList.add('active');
        });
        document.getElementById('modalClose').addEventListener('click', function () {
            document.getElementById('loadModal').classList.remove('active');
        });
        window.addEventListener('click', function (e) {
            if (e.target.id === 'loadModal') document.getElementById('loadModal').classList.remove('active');
            if (e.target.id === 'saveModal') document.getElementById('saveModal').classList.remove('active');
        });
    }

    function setControlsDisabled(disabled) {
        document.getElementById('annealingTemp').disabled = disabled;
        document.getElementById('coolingRate').disabled = disabled;
        document.getElementById('holdingTime').disabled = disabled;
        document.getElementById('glassThickness').disabled = disabled;
    }

    async function saveSnapshot() {
        var name = document.getElementById('saveName').value || '未命名';
        try {
            var procResp = await fetch('/api/process-params', {
                method: 'POST',
                headers: { 'Content-Type': 'application/json' },
                body: JSON.stringify({
                    name: name,
                    annealing_temp: sim.annealingTemp - 273,
                    cooling_rate: sim.coolingRate,
                    holding_time: sim.holdingTime,
                    glass_thickness: sim.thickness
                })
            });
            var procData = await procResp.json();
            var T_arr = [];
            var S_arr = [];
            var Tf_arr = [];
            for (var i = 0; i < sim.N; i++) {
                T_arr.push(sim.T[i]);
                S_arr.push(sim.stress[i]);
                Tf_arr.push(sim.Tf[i]);
            }
            var surfT = (sim.T[0] + sim.T[sim.N - 1]) / 2;
            var centerT = sim.T[Math.floor(sim.N / 2)];
            var maxS = GM.Diagnostics.computeMaxStress(sim.stress, sim.N);
            var opd = GM.Diagnostics.computeOPD(sim.stress, sim.thickness, sim.N);
            var surfStress = GM.Diagnostics.computeSurfaceStress(sim.stress, sim.N);
            var centerStress = GM.Diagnostics.computeCenterStress(sim.stress, sim.N);
            var stressGrad = GM.Diagnostics.computeStressGradient(sim.stress, sim.thickness, sim.N);
            var tempGrad = GM.Diagnostics.computeTempGradient(sim.T, sim.thickness, sim.N);
            var avgTf = GM.Diagnostics.computeAvgTf(sim.Tf, sim.N);

            var pronyInfo = GM.Viscoelastic.pronyTerms.map(function(t) {
                return 'w=' + t.wk + ',τ×' + t.tauK_ratio;
            }).join(';');

            await fetch('/api/stress-snapshots', {
                method: 'POST',
                headers: { 'Content-Type': 'application/json' },
                body: JSON.stringify({
                    process_id: procData.id,
                    time_step: sim.time,
                    temperature_json: JSON.stringify(T_arr),
                    stress_json: JSON.stringify(S_arr),
                    fictive_temp_json: JSON.stringify(Tf_arr),
                    surface_temp: surfT - 273,
                    center_temp: centerT - 273,
                    max_stress: maxS,
                    opd: opd,
                    surface_stress: surfStress,
                    center_stress: centerStress,
                    stress_gradient: stressGrad,
                    temp_gradient: tempGrad,
                    avg_fictive_temp: avgTf,
                    peak_stress: sim.peakStress,
                    relaxation_model: pronyInfo
                })
            });
            showToast('快照已保存：峰值应力 ' + sim.peakStress.toFixed(2) + ' MPa，最大应力 ' + maxS.toFixed(2) + ' MPa');
        } catch (err) {
            showToast('保存失败: ' + err.message);
        }
    }

    async function loadRecords() {
        try {
            var resp = await fetch('/api/process-params');
            var records = await resp.json();
            var listEl = document.getElementById('loadList');
            if (records.length === 0) {
                listEl.innerHTML = '<div class="no-data">暂无保存记录</div>';
                return;
            }
            var html = '';
            for (var i = 0; i < records.length; i++) {
                var r = records[i];
                var snapshotData = '';
                try {
                    var snapResp = await fetch('/api/stress-snapshots/' + r.id);
                    var snapshots = await snapResp.json();
                    if (snapshots.length > 0) {
                        var last = snapshots[snapshots.length - 1];
                        var maxS = last.max_stress !== undefined ? last.max_stress : null;
                        var opd = last.opd !== undefined ? last.opd : null;
                        var surfStress = last.surface_stress !== undefined ? last.surface_stress : null;
                        var centerStress = last.center_stress !== undefined ? last.center_stress : null;
                        var avgTf = last.avg_fictive_temp !== undefined ? last.avg_fictive_temp : null;
                        var peakS = last.peak_stress !== undefined ? last.peak_stress : null;
                        snapshotData = '<div class="snapshot-metrics">';
                        if (peakS !== null) snapshotData += '<span class="metric">峰值应力: <strong>' + peakS.toFixed(2) + '</strong> MPa</span>';
                        if (maxS !== null) snapshotData += '<span class="metric">最大应力: <strong>' + maxS.toFixed(2) + '</strong> MPa</span>';
                        if (opd !== null) snapshotData += '<span class="metric">OPD: <strong>' + opd.toFixed(1) + '</strong> nm</span>';
                        if (surfStress !== null) snapshotData += '<span class="metric">表面: <strong>' + surfStress.toFixed(2) + '</strong> MPa</span>';
                        if (centerStress !== null) snapshotData += '<span class="metric">中心: <strong>' + centerStress.toFixed(2) + '</strong> MPa</span>';
                        if (avgTf !== null) snapshotData += '<span class="metric">Tf: <strong>' + avgTf.toFixed(1) + '</strong> °C</span>';
                        snapshotData += '</div>';
                    }
                } catch (e) { }
                html += '<div class="load-item" data-id="' + r.id + '">';
                html += '<div class="load-item-info">';
                html += '<div class="load-item-name">' + escapeHtml(r.name) + '</div>';
                html += '<div class="load-item-details">';
                html += '退火温度: ' + r.annealing_temp + '°C | ';
                html += '冷却速率: ' + r.cooling_rate + '°C/min | ';
                html += '厚度: ' + (r.glass_thickness * 1000).toFixed(0) + 'mm | ';
                html += (r.created_at || '');
                html += '</div>';
                html += snapshotData;
                html += '</div>';
                html += '<div class="load-item-actions">';
                html += '<button class="btn btn-primary btn-load" data-id="' + r.id + '">加载</button>';
                html += '<button class="btn btn-danger btn-delete" data-id="' + r.id + '">删除</button>';
                html += '</div></div>';
            }
            listEl.innerHTML = html;
            listEl.querySelectorAll('.btn-load').forEach(function (btn) {
                btn.addEventListener('click', function (e) {
                    e.stopPropagation();
                    loadSnapshot(parseInt(this.dataset.id));
                });
            });
            listEl.querySelectorAll('.btn-delete').forEach(function (btn) {
                btn.addEventListener('click', async function (e) {
                    e.stopPropagation();
                    var id = parseInt(this.dataset.id);
                    await fetch('/api/process-params/' + id, { method: 'DELETE' });
                    loadRecords();
                });
            });
        } catch (err) {
            document.getElementById('loadList').innerHTML = '<div class="no-data">加载失败</div>';
        }
    }

    async function loadSnapshot(processId) {
        try {
            var resp = await fetch('/api/stress-snapshots/' + processId);
            var snapshots = await resp.json();
            if (snapshots.length === 0) { showToast('无快照数据'); return; }
            var procResp = await fetch('/api/process-params/' + processId);
            var proc = await procResp.json();
            stopAnim();
            sim.running = false;
            sim.paused = false;
            sim.annealingTemp = proc.annealing_temp + 273;
            sim.coolingRate = proc.cooling_rate;
            sim.holdingTime = proc.holding_time;
            sim.thickness = proc.glass_thickness;
            document.getElementById('annealingTemp').value = proc.annealing_temp;
            document.getElementById('annealingTempVal').textContent = proc.annealing_temp;
            document.getElementById('coolingRate').value = proc.cooling_rate;
            document.getElementById('coolingRateVal').textContent = proc.cooling_rate;
            document.getElementById('holdingTime').value = proc.holding_time;
            document.getElementById('holdingTimeVal').textContent = proc.holding_time;
            document.getElementById('glassThickness').value = Math.round(proc.glass_thickness * 1000);
            document.getElementById('glassThicknessVal').textContent = Math.round(proc.glass_thickness * 1000);
            var lastSnap = snapshots[snapshots.length - 1];
            var T_arr = JSON.parse(lastSnap.temperature_json);
            var S_arr = JSON.parse(lastSnap.stress_json);
            var Tf_arr = JSON.parse(lastSnap.fictive_temp_json);
            sim.N = T_arr.length;
            sim.dx = sim.thickness / (sim.N - 1);
            sim.dt = 0.4 * sim.dx * sim.dx / GM.Material.alpha_th;
            sim.T = new Float64Array(T_arr);
            sim.Tf = new Float64Array(Tf_arr);
            sim.stress = new Float64Array(S_arr);
            sim.time = lastSnap.time_step;
            sim.phase = 'done';
            sim.history = [];
            sim.peakStress = lastSnap.peak_stress || GM.Diagnostics.computeMaxStress(sim.stress, sim.N);
            GM.Viscoelastic.resetInternalState(sim.N);
            document.getElementById('btnStart').disabled = false;
            document.getElementById('btnPause').disabled = true;
            document.getElementById('btnStart').textContent = '▶ 开始';
            setControlsDisabled(false);
            document.getElementById('loadModal').classList.remove('active');
            render();
            showToast('快照已加载');
        } catch (err) {
            showToast('加载失败: ' + err.message);
        }
    }

    function escapeHtml(str) {
        var div = document.createElement('div');
        div.appendChild(document.createTextNode(str));
        return div.innerHTML;
    }

    function showToast(msg) {
        var toast = document.createElement('div');
        toast.textContent = msg;
        toast.style.cssText = 'position:fixed;bottom:30px;left:50%;transform:translateX(-50%);background:rgba(16,185,129,0.95);color:#fff;padding:10px 24px;border-radius:8px;font-size:14px;z-index:9999;animation:fadeIn 0.3s;';
        document.body.appendChild(toast);
        setTimeout(function () {
            toast.style.opacity = '0';
            toast.style.transition = 'opacity 0.3s';
            setTimeout(function () { toast.remove(); }, 300);
        }, 2000);
    }

    var profileEditor = {
        canvas: null,
        ctx: null,
        points: [],
        selectedIndex: -1,
        dragging: false,
        margin: { top: 40, bottom: 50, left: 70, right: 50 },
        useCustomProfile: false,

        init: function() {
            this.canvas = document.getElementById('profileCanvas');
            this.ctx = this.canvas.getContext('2d');
            this.resetProfile();
            this.bindEvents();
        },

        getDefaultProfile: function() {
            var Tg = 823 - 273;
            return [
                { time: 0, temp: 25 },
                { time: 200, temp: Tg + 30 },
                { time: 500, temp: Tg + 30 },
                { time: 1200, temp: Tg - 80 },
                { time: 1800, temp: 25 }
            ];
        },

        resetProfile: function() {
            this.points = this.getDefaultProfile();
            this.selectedIndex = -1;
            this.render();
            this.updateInfo();
        },

        toKelvinProfile: function() {
            return this.points.map(function(p) {
                return { time: p.time, temp: p.temp + 273 };
            });
        },

        render: function() {
            var ctx = this.ctx;
            var W = this.canvas.width;
            var H = this.canvas.height;
            var margin = this.margin;
            var plotW = W - margin.left - margin.right;
            var plotH = H - margin.top - margin.bottom;

            ctx.fillStyle = '#0a0e1a';
            ctx.fillRect(0, 0, W, H);

            var maxTime = Math.max.apply(null, this.points.map(function(p) { return p.time; }));
            var minTemp = 0;
            var maxTemp = 800;

            ctx.strokeStyle = 'rgba(255,255,255,0.05)';
            ctx.lineWidth = 1;
            for (var t = 0; t <= 5; t++) {
                var x = margin.left + (t / 5) * plotW;
                ctx.beginPath();
                ctx.moveTo(x, margin.top);
                ctx.lineTo(x, margin.top + plotH);
                ctx.stroke();
                var timeVal = (t / 5) * maxTime;
                ctx.fillStyle = '#5a6478';
                ctx.font = '10px monospace';
                ctx.textAlign = 'center';
                ctx.fillText(Math.round(timeVal) + 's', x, margin.top + plotH + 18);
            }
            for (var t = 0; t <= 8; t++) {
                var y = margin.top + plotH - (t / 8) * plotH;
                ctx.beginPath();
                ctx.moveTo(margin.left, y);
                ctx.lineTo(margin.left + plotW, y);
                ctx.stroke();
                var tempVal = minTemp + (t / 8) * (maxTemp - minTemp);
                ctx.fillStyle = '#5a6478';
                ctx.font = '10px monospace';
                ctx.textAlign = 'right';
                ctx.fillText(Math.round(tempVal) + '°C', margin.left - 8, y + 4);
            }

            var Tg = 823 - 273;
            var tgY = margin.top + plotH - ((Tg - minTemp) / (maxTemp - minTemp)) * plotH;
            ctx.strokeStyle = 'rgba(245, 158, 11, 0.5)';
            ctx.setLineDash([5, 5]);
            ctx.beginPath();
            ctx.moveTo(margin.left, tgY);
            ctx.lineTo(margin.left + plotW, tgY);
            ctx.stroke();
            ctx.setLineDash([]);
            ctx.fillStyle = '#f59e0b';
            ctx.font = '10px monospace';
            ctx.textAlign = 'left';
            ctx.fillText('Tg = ' + Tg + '°C', margin.left + 8, tgY - 6);

            var grad = ctx.createLinearGradient(margin.left, margin.top, margin.left, margin.top + plotH);
            grad.addColorStop(0, 'rgba(239, 68, 68, 0.1)');
            grad.addColorStop(0.5, 'rgba(6, 182, 212, 0.05)');
            grad.addColorStop(1, 'rgba(59, 130, 246, 0.1)');
            ctx.fillStyle = grad;
            ctx.beginPath();
            for (var i = 0; i < this.points.length; i++) {
                var p = this.points[i];
                var x = margin.left + (p.time / maxTime) * plotW;
                var y = margin.top + plotH - ((p.temp - minTemp) / (maxTemp - minTemp)) * plotH;
                if (i === 0) ctx.moveTo(x, y);
                else ctx.lineTo(x, y);
            }
            ctx.lineTo(margin.left + plotW, margin.top + plotH);
            ctx.lineTo(margin.left, margin.top + plotH);
            ctx.closePath();
            ctx.fill();

            ctx.strokeStyle = '#06b6d4';
            ctx.lineWidth = 2.5;
            ctx.beginPath();
            for (var i = 0; i < this.points.length; i++) {
                var p = this.points[i];
                var x = margin.left + (p.time / maxTime) * plotW;
                var y = margin.top + plotH - ((p.temp - minTemp) / (maxTemp - minTemp)) * plotH;
                if (i === 0) ctx.moveTo(x, y);
                else ctx.lineTo(x, y);
            }
            ctx.stroke();

            for (var i = 0; i < this.points.length; i++) {
                var p = this.points[i];
                var x = margin.left + (p.time / maxTime) * plotW;
                var y = margin.top + plotH - ((p.temp - minTemp) / (maxTemp - minTemp)) * plotH;

                var isSelected = i === this.selectedIndex;
                var isEndpoint = i === 0 || i === this.points.length - 1;

                ctx.fillStyle = isSelected ? '#f59e0b' : '#06b6d4';
                ctx.strokeStyle = '#fff';
                ctx.lineWidth = 2;
                ctx.beginPath();
                ctx.arc(x, y, isSelected ? 8 : 6, 0, Math.PI * 2);
                ctx.fill();
                ctx.stroke();

                if (isSelected) {
                    ctx.fillStyle = '#fff';
                    ctx.font = '11px monospace';
                    ctx.textAlign = 'center';
                    ctx.fillText(p.time + 's, ' + p.temp + '°C', x, y - 12);
                }
            }

            ctx.strokeStyle = 'rgba(255,255,255,0.3)';
            ctx.lineWidth = 1;
            ctx.strokeRect(margin.left, margin.top, plotW, plotH);

            ctx.fillStyle = '#aaa';
            ctx.font = '11px monospace';
            ctx.textAlign = 'center';
            ctx.fillText('时间', margin.left + plotW / 2, H - 10);
            ctx.save();
            ctx.translate(20, margin.top + plotH / 2);
            ctx.rotate(-Math.PI / 2);
            ctx.fillText('温度', 0, 0);
            ctx.restore();
        },

        getPointAtPos: function(px, py) {
            var maxTime = Math.max.apply(null, this.points.map(function(p) { return p.time; }));
            var minTemp = 0;
            var maxTemp = 800;
            var margin = this.margin;
            var plotW = this.canvas.width - margin.left - margin.right;
            var plotH = this.canvas.height - margin.top - margin.bottom;

            for (var i = 0; i < this.points.length; i++) {
                var p = this.points[i];
                var x = margin.left + (p.time / maxTime) * plotW;
                var y = margin.top + plotH - ((p.temp - minTemp) / (maxTemp - minTemp)) * plotH;
                var dist = Math.sqrt((px - x) * (px - x) + (py - y) * (py - y));
                if (dist < 12) return i;
            }
            return -1;
        },

        updatePointFromPos: function(px, py) {
            if (this.selectedIndex < 0) return;
            var maxTime = Math.max.apply(null, this.points.map(function(p) { return p.time; }));
            var minTemp = 0;
            var maxTemp = 800;
            var margin = this.margin;
            var plotW = this.canvas.width - margin.left - margin.right;
            var plotH = this.canvas.height - margin.top - margin.bottom;

            var time = ((px - margin.left) / plotW) * maxTime;
            var temp = ((margin.top + plotH - py) / plotH) * (maxTemp - minTemp) + minTemp;

            time = Math.max(0, Math.min(maxTime, Math.round(time)));
            temp = Math.max(minTemp, Math.min(maxTemp, Math.round(temp)));

            if (this.selectedIndex > 0 && this.selectedIndex < this.points.length - 1) {
                time = Math.max(this.points[this.selectedIndex - 1].time + 1, 
                               Math.min(this.points[this.selectedIndex + 1].time - 1, time));
            }

            this.points[this.selectedIndex].time = time;
            this.points[this.selectedIndex].temp = temp;

            this.updateEditForm();
            this.render();
            this.updateInfo();
        },

        updateInfo: function() {
            document.getElementById('pointCount').textContent = this.points.length;
            var maxTime = Math.max.apply(null, this.points.map(function(p) { return p.time; }));
            document.getElementById('totalTime').textContent = maxTime + ' s';
            if (this.selectedIndex >= 0) {
                var p = this.points[this.selectedIndex];
                document.getElementById('selectedPointInfo').textContent = 
                    '#' + (this.selectedIndex + 1) + ': ' + p.time + 's, ' + p.temp + '°C';
            } else {
                document.getElementById('selectedPointInfo').textContent = '无';
            }
        },

        updateEditForm: function() {
            if (this.selectedIndex >= 0 && this.selectedIndex < this.points.length) {
                document.getElementById('pointEditForm').style.display = 'flex';
                document.getElementById('editPointTime').value = this.points[this.selectedIndex].time;
                document.getElementById('editPointTemp').value = this.points[this.selectedIndex].temp;
            } else {
                document.getElementById('pointEditForm').style.display = 'none';
            }
        },

        addPoint: function() {
            if (this.points.length >= 10) {
                showToast('最多支持10个节点');
                return;
            }
            var maxTime = Math.max.apply(null, this.points.map(function(p) { return p.time; }));
            var newTime = maxTime / 2;
            var newTemp = 400;
            var insertIdx = 1;
            for (var i = 0; i < this.points.length - 1; i++) {
                if (this.points[i].time <= newTime && this.points[i + 1].time >= newTime) {
                    insertIdx = i + 1;
                    break;
                }
            }
            this.points.splice(insertIdx, 0, { time: Math.round(newTime), temp: newTemp });
            this.selectedIndex = insertIdx;
            this.render();
            this.updateInfo();
            this.updateEditForm();
        },

        deleteSelected: function() {
            if (this.selectedIndex >= 0 && this.selectedIndex < this.points.length) {
                if (this.points.length <= 3) {
                    showToast('至少保留3个节点');
                    return;
                }
                if (this.selectedIndex === 0 || this.selectedIndex === this.points.length - 1) {
                    showToast('不能删除首尾节点');
                    return;
                }
                this.points.splice(this.selectedIndex, 1);
                this.selectedIndex = -1;
                this.render();
                this.updateInfo();
                this.updateEditForm();
            }
        },

        applyProfile: function() {
            sim.tempProfile = this.toKelvinProfile();
            profileEditor.useCustomProfile = true;
            showToast('温度曲线已应用到模拟');
            document.getElementById('profileEditorModal').classList.remove('active');
        },

        bindEvents: function() {
            var self = this;
            this.canvas.addEventListener('mousedown', function(e) {
                var rect = self.canvas.getBoundingClientRect();
                var scaleX = self.canvas.width / rect.width;
                var scaleY = self.canvas.height / rect.height;
                var px = (e.clientX - rect.left) * scaleX;
                var py = (e.clientY - rect.top) * scaleY;

                var idx = self.getPointAtPos(px, py);
                if (idx >= 0) {
                    self.selectedIndex = idx;
                    self.dragging = true;
                    self.updateInfo();
                    self.updateEditForm();
                    self.render();
                }
            });

            this.canvas.addEventListener('mousemove', function(e) {
                if (!self.dragging || self.selectedIndex < 0) return;
                var rect = self.canvas.getBoundingClientRect();
                var scaleX = self.canvas.width / rect.width;
                var scaleY = self.canvas.height / rect.height;
                var px = (e.clientX - rect.left) * scaleX;
                var py = (e.clientY - rect.top) * scaleY;
                self.updatePointFromPos(px, py);
            });

            this.canvas.addEventListener('mouseup', function() {
                self.dragging = false;
            });

            this.canvas.addEventListener('mouseleave', function() {
                self.dragging = false;
            });

            document.getElementById('btnAddPoint').addEventListener('click', function() {
                self.addPoint();
            });

            document.getElementById('btnDeletePoint').addEventListener('click', function() {
                self.deleteSelected();
            });

            document.getElementById('btnResetProfile').addEventListener('click', function() {
                self.resetProfile();
                self.updateEditForm();
            });

            document.getElementById('btnApplyProfile').addEventListener('click', function() {
                self.applyProfile();
            });

            document.getElementById('btnUpdatePoint').addEventListener('click', function() {
                if (self.selectedIndex >= 0) {
                    var time = parseInt(document.getElementById('editPointTime').value) || 0;
                    var temp = parseInt(document.getElementById('editPointTemp').value) || 0;
                    self.points[self.selectedIndex].time = Math.max(0, time);
                    self.points[self.selectedIndex].temp = Math.max(0, Math.min(800, temp));
                    self.points.sort(function(a, b) { return a.time - b.time; });
                    for (var i = 0; i < self.points.length; i++) {
                        if (self.points[i].time === time) {
                            self.selectedIndex = i;
                            break;
                        }
                    }
                    self.render();
                    self.updateInfo();
                    showToast('节点已更新');
                }
            });

            document.getElementById('btnProfileEditor').addEventListener('click', function() {
                document.getElementById('profileEditorModal').classList.add('active');
                setTimeout(function() { self.render(); }, 50);
            });

            document.getElementById('profileEditorClose').addEventListener('click', function() {
                document.getElementById('profileEditorModal').classList.remove('active');
            });
        }
    };

    function updateProgress() {
        if (!sim.running) return;
        var progress = 0;
        if (sim.phase === 'heating') {
            progress = 0.1;
        } else if (sim.phase === 'holding') {
            progress = 0.1 + 0.4 * (sim.holdTimer / sim.holdingTime);
        } else if (sim.phase === 'cooling') {
            var surfT = (sim.T[0] + sim.T[sim.N - 1]) / 2;
            var coolProgress = (sim.annealingTemp - surfT) / (sim.annealingTemp - GM.Material.T_ref);
            progress = 0.5 + 0.5 * Math.min(1, Math.max(0, coolProgress));
        } else if (sim.phase === 'done') {
            progress = 1;
        }
        var percent = Math.round(progress * 100);
        document.getElementById('progressFill').style.width = percent + '%';
        document.getElementById('progressText').textContent = percent + '%';
    }

    async function runOptimization() {
        var btn = document.getElementById('btnOptimize');
        btn.disabled = true;
        btn.textContent = '优化中...';
        document.getElementById('optimizeResult').style.display = 'block';
        document.getElementById('optimizeResult').innerHTML = '<div style="text-align:center;padding:20px;color:#06b6d4;">🔄 正在搜索最优工艺参数...</div>';

        try {
            var qualityLevel = document.getElementById('qualityLevel').value;
            var response = await fetch('/api/optimize-annealing', {
                method: 'POST',
                headers: { 'Content-Type': 'application/json' },
                body: JSON.stringify({
                    annealingTemp: sim.annealingTemp,
                    coolingRate: sim.coolingRate,
                    holdingTime: sim.holdingTime,
                    thickness: sim.thickness,
                    targetLevel: qualityLevel,
                    optimizeType: 'simple'
                })
            });
            var result = await response.json();
            displayOptimizeResult(result);

            document.getElementById('annealingTemp').value = result.bestParams.annealingTemp;
            document.getElementById('annealingTempVal').textContent = result.bestParams.annealingTemp;
            document.getElementById('coolingRate').value = result.bestParams.coolingRate;
            document.getElementById('coolingRateVal').textContent = result.bestParams.coolingRate;
            document.getElementById('holdingTime').value = result.bestParams.holdingTime;
            document.getElementById('holdingTimeVal').textContent = result.bestParams.holdingTime;

            sim.annealingTemp = result.bestParams.annealingTemp + 273;
            sim.coolingRate = result.bestParams.coolingRate;
            sim.holdingTime = result.bestParams.holdingTime;

            showToast('优化完成！已应用最优参数');
        } catch (err) {
            document.getElementById('optimizeResult').innerHTML = 
                '<div style="color:#ef4444;text-align:center;padding:12px;">优化失败: ' + err.message + '</div>';
        } finally {
            btn.disabled = false;
            btn.textContent = '✨ 自动优化';
        }
    }

    async function getSuggestion() {
        var btn = document.getElementById('btnSuggest');
        btn.disabled = true;
        btn.textContent = '分析中...';
        document.getElementById('optimizeResult').style.display = 'block';
        document.getElementById('optimizeResult').innerHTML = '<div style="text-align:center;padding:20px;color:#06b6d4;">💡 正在分析工艺建议...</div>';

        try {
            var qualityLevel = document.getElementById('qualityLevel').value;
            var thickness = parseInt(document.getElementById('glassThickness').value);
            var response = await fetch('/api/suggest-process', {
                method: 'POST',
                headers: { 'Content-Type': 'application/json' },
                body: JSON.stringify({
                    thickness: thickness,
                    qualityLevel: qualityLevel
                })
            });
            var result = await response.json();
            displayOptimizeResult(result);
            showToast('工艺建议已生成');
        } catch (err) {
            document.getElementById('optimizeResult').innerHTML = 
                '<div style="color:#ef4444;text-align:center;padding:12px;">获取建议失败: ' + err.message + '</div>';
        } finally {
            btn.disabled = false;
            btn.textContent = '💡 工艺建议';
        }
    }

    async function evaluateCurrent() {
        if (!sim.stress) {
            showToast('请先运行模拟');
            return;
        }
        var btn = document.getElementById('btnEvaluate');
        btn.disabled = true;
        btn.textContent = '判定中...';
        document.getElementById('optimizeResult').style.display = 'block';
        document.getElementById('optimizeResult').innerHTML = '<div style="text-align:center;padding:20px;color:#06b6d4;">📊 正在进行合格判定...</div>';

        try {
            var qualityLevel = document.getElementById('qualityLevel').value;
            var maxS = GM.Diagnostics.computeMaxStress(sim.stress, sim.N);
            var surfS = GM.Diagnostics.computeSurfaceStress(sim.stress, sim.N);
            var centerS = GM.Diagnostics.computeCenterStress(sim.stress, sim.N);
            var opd = GM.Diagnostics.computeOPD(sim.stress, sim.thickness, sim.N);

            var response = await fetch('/api/evaluate-stress', {
                method: 'POST',
                headers: { 'Content-Type': 'application/json' },
                body: JSON.stringify({
                    result: {
                        maxStress: maxS,
                        surfaceStress: surfS,
                        centerStress: centerS,
                        OPD: opd
                    },
                    level: qualityLevel
                })
            });
            var evalResult = await response.json();
            displayEvaluationResult(evalResult);
        } catch (err) {
            document.getElementById('optimizeResult').innerHTML = 
                '<div style="color:#ef4444;text-align:center;padding:12px;">判定失败: ' + err.message + '</div>';
        } finally {
            btn.disabled = false;
            btn.textContent = '📊 合格判定';
        }
    }

    function displayOptimizeResult(result) {
        var html = '';
        var evaluation = result.bestEvaluation;

        html += '<div class="evaluation-summary ' + (evaluation.passed ? 'pass' : 'fail') + '">';
        html += '<div class="result-score">' + evaluation.score + ' 分</div>';
        html += '<div>';
        html += '<div style="font-size:14px;font-weight:600;color:' + (evaluation.passed ? '#10b981' : '#ef4444') + ';">';
        html += evaluation.passed ? '✅ 符合 ' + evaluation.level + ' 要求' : '❌ 未达 ' + evaluation.level + ' 要求';
        html += '</div>';
        html += '<div style="font-size:11px;color:#8892a4;margin-top:2px;">迭代 ' + result.iterations + ' 次</div>';
        html += '</div></div>';

        if (result.bestParams) {
            html += '<div class="result-item"><span class="result-label">最优退火温度</span>';
            html += '<span class="result-value">' + result.bestParams.annealingTemp + ' °C</span></div>';
            html += '<div class="result-item"><span class="result-label">最优冷却速率</span>';
            html += '<span class="result-value">' + result.bestParams.coolingRate + ' °C/min</span></div>';
            html += '<div class="result-item"><span class="result-label">最优保温时间</span>';
            html += '<span class="result-value">' + result.bestParams.holdingTime + ' s</span></div>';
        }

        html += '<div class="result-item"><span class="result-label">最大应力</span>';
        html += '<span class="' + (evaluation.passed ? 'result-pass' : 'result-fail') + '">' + evaluation.result.maxStress.toFixed(3) + ' MPa</span></div>';
        html += '<div class="result-item"><span class="result-label">光程差 (OPD)</span>';
        html += '<span class="' + (evaluation.passed ? 'result-pass' : 'result-fail') + '">' + evaluation.result.OPD.toFixed(1) + ' nm</span></div>';
        html += '<div class="result-item"><span class="result-label">表面应力</span>';
        html += '<span class="result-value">' + evaluation.result.surfaceStress.toFixed(3) + ' MPa</span></div>';
        html += '<div class="result-item"><span class="result-label">中心应力</span>';
        html += '<span class="result-value">' + evaluation.result.centerStress.toFixed(3) + ' MPa</span></div>';

        if (evaluation.issues && evaluation.issues.length > 0) {
            html += '<div style="margin-top:8px;">';
            for (var i = 0; i < evaluation.issues.length; i++) {
                var issue = evaluation.issues[i];
                html += '<div class="issue-item ' + issue.severity + '">' + issue.message + '</div>';
            }
            html += '</div>';
        }

        document.getElementById('optimizeResult').innerHTML = html;
    }

    function displayEvaluationResult(evaluation) {
        var html = '';
        html += '<div class="evaluation-summary ' + (evaluation.passed ? 'pass' : 'fail') + '">';
        html += '<div class="result-score">' + evaluation.score + ' 分</div>';
        html += '<div>';
        html += '<div style="font-size:14px;font-weight:600;color:' + (evaluation.passed ? '#10b981' : '#ef4444') + ';">';
        html += evaluation.passed ? '✅ 符合 ' + evaluation.level + ' 要求' : '❌ 未达 ' + evaluation.level + ' 要求';
        html += '</div>';
        html += '<div style="font-size:11px;color:#8892a4;margin-top:2px;">应力合格判定</div>';
        html += '</div></div>';

        html += '<div class="result-item"><span class="result-label">最大应力</span>';
        html += '<span class="' + (evaluation.result.maxStress <= evaluation.criteria.maxStress ? 'result-pass' : 'result-fail') + '">';
        html += evaluation.result.maxStress.toFixed(3) + ' / ' + evaluation.criteria.maxStress + ' MPa</span></div>';
        html += '<div class="result-item"><span class="result-label">光程差 (OPD)</span>';
        html += '<span class="' + (evaluation.result.OPD <= evaluation.criteria.maxOPD ? 'result-pass' : 'result-fail') + '">';
        html += evaluation.result.OPD.toFixed(1) + ' / ' + evaluation.criteria.maxOPD + ' nm</span></div>';
        html += '<div class="result-item"><span class="result-label">应力梯度</span>';
        html += '<span class="' + (evaluation.result.gradient <= evaluation.criteria.maxGradient ? 'result-pass' : 'result-fail') + '">';
        html += evaluation.result.gradient.toFixed(3) + ' / ' + evaluation.criteria.maxGradient + ' MPa/mm</span></div>';

        if (evaluation.issues && evaluation.issues.length > 0) {
            html += '<div style="margin-top:8px;">';
            for (var i = 0; i < evaluation.issues.length; i++) {
                var issue = evaluation.issues[i];
                html += '<div class="issue-item ' + issue.severity + '">' + issue.message + '</div>';
            }
            html += '</div>';
        }

        document.getElementById('optimizeResult').innerHTML = html;
    }

    function bindAdvancedControls() {
        document.getElementById('btnOptimize').addEventListener('click', runOptimization);
        document.getElementById('btnSuggest').addEventListener('click', getSuggestion);
        document.getElementById('btnEvaluate').addEventListener('click', evaluateCurrent);
    }

    function init() {
        initSim();
        initCanvases();
        bindControls();
        bindAdvancedControls();
        profileEditor.init();
        render();
    }

    var _origRender = render;
    render = function() {
        _origRender();
        updateProgress();
    };

    if (document.readyState === 'loading') {
        document.addEventListener('DOMContentLoaded', init);
    } else {
        init();
    }
})();
