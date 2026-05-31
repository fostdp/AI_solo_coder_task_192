'use strict';

const GM = {
    Material: {
        rho: 2500,
        cp: 830,
        k: 1.1,
        get alpha_th() { return this.k / (this.rho * this.cp); },
        E: 70e9,
        nu: 0.22,
        alpha_g: 9e-6,
        alpha_l: 30e-6,
        Tg: 823,
        C_stress_optic: 2.7e-12,
        T_ref: 293,
        get dAlpha() { return this.alpha_l - this.alpha_g; },
        get E_eff() { return this.E / (1 - this.nu); }
    }
};

function fastPow10(x) {
    if (x > 20) return 1e20;
    if (x < -5) return 1e-5;
    return Math.pow(10, x);
}

GM.Thermal = {
    vft: function(T, T0, A, B) {
        if (T <= T0 + 1) return 1e20;
        return fastPow10(A + B / (T - T0));
    },
    vftStructural: function(T, Tf, T0, A, B) {
        if (T <= T0 + 1 || Tf <= T0 + 1) return 1e20;
        var x = 0.5 * (1 / (T - T0) + 1 / (Tf - T0));
        return fastPow10(A + B * x);
    },
    viscosityTau: function(T) {
        return this.vft(T, 373, -18.5, 9000);
    },
    structuralTau: function(T, Tf) {
        return this.vftStructural(T, Tf, 373, -17.0, 9000);
    },
    solve: function(T, dT_env, r, N, T_new) {
        T_new[0] = T[0] + dT_env;
        T_new[N - 1] = T[N - 1] + dT_env;
        for (var i = 1; i < N - 1; i++) {
            T_new[i] = T[i] + r * (T[i + 1] - 2 * T[i] + T[i - 1]);
        }
    }
};

GM.Structural = {
    evolve: function(T, Tf, dt, N) {
        for (var i = 0; i < N; i++) {
            var tau_s = GM.Thermal.structuralTau(T[i], Tf[i]);
            var rate = dt / tau_s;
            if (rate > 1) rate = 1;
            Tf[i] += rate * (T[i] - Tf[i]);
        }
    },
    freeStrain: function(T, Tf, N, eps_free) {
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

    initInternalState: function(N) {
        var terms = this.pronyTerms;
        this._stressK = [];
        for (var k = 0; k < terms.length; k++) {
            this._stressK.push(new Float64Array(N));
        }
    },

    resetInternalState: function(N) {
        if (!this._stressK) {
            this.initInternalState(N);
            return;
        }
        for (var k = 0; k < this._stressK.length; k++) {
            for (var i = 0; i < N; i++) {
                this._stressK[k][i] = 0;
            }
        }
    },

    evolve: function(T, stress, eps_avg, eps_free, dt, N, sigma_el, stressK) {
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
            var sK = stressK[k];

            for (var i = 0; i < N; i++) {
                var tau_base = GM.Thermal.viscosityTau(T[i]);
                var tau_k = tau_base * tau_ratio;
                var rate = dt / tau_k;
                if (rate > 1) rate = 1;
                sK[i] += rate * (wk * sigma_el[i] - sK[i]);
                stress[i] += sK[i];
            }
        }
    }
};

GM.Diagnostics = {
    computeMaxStress: function(stress, N) {
        var maxS = 0;
        for (var i = 0; i < N; i++) {
            if (Math.abs(stress[i]) > maxS) maxS = Math.abs(stress[i]);
        }
        return maxS / 1e6;
    },
    computeSurfaceStress: function(stress, N) {
        return (stress[0] + stress[N - 1]) / 2 / 1e6;
    },
    computeCenterStress: function(stress, N) {
        return stress[Math.floor(N / 2)] / 1e6;
    },
    computeOPD: function(stress, thickness, N) {
        var C = GM.Material.C_stress_optic;
        var layerThick = thickness / N;
        var opd = 0;
        for (var i = 0; i < N; i++) {
            opd += C * stress[i] * layerThick;
        }
        return opd * 1e9;
    }
};

function runAnnealingSimulation(params) {
    var N = params.N || 30;
    var annealingTemp = params.annealingTemp || 823;
    var coolingRate = params.coolingRate || 10;
    var holdingTime = params.holdingTime || 300;
    var thickness = params.thickness || 0.01;
    var tempProfile = params.tempProfile || null;

    var dx = thickness / (N - 1);
    var dt = 0.4 * dx * dx / GM.Material.alpha_th;
    var alpha_th = GM.Material.alpha_th;

    var T = new Float64Array(N);
    var Tf = new Float64Array(N);
    var stress = new Float64Array(N);
    var T_new = new Float64Array(N);
    var eps_free = new Float64Array(N);
    var sigma_el = new Float64Array(N);

    var stressK = [];
    for (var k = 0; k < GM.Viscoelastic.pronyTerms.length; k++) {
        stressK.push(new Float64Array(N));
    }

    for (var i = 0; i < N; i++) {
        T[i] = GM.Material.T_ref;
        Tf[i] = GM.Material.T_ref;
        stress[i] = 0;
    }

    var time = 0;
    var phase = 'heating';
    var holdTimer = 0;
    var peakStress = 0;
    var coolRateKperS = coolingRate / 60;
    var maxSteps = 200000;
    var steps = 0;

    function getTargetTemp(currentTime) {
        if (!tempProfile) return null;
        for (var i = 0; i < tempProfile.length - 1; i++) {
            var p0 = tempProfile[i];
            var p1 = tempProfile[i + 1];
            if (currentTime >= p0.time && currentTime <= p1.time) {
                var t = (currentTime - p0.time) / (p1.time - p0.time);
                return p0.temp + (p1.temp - p0.temp) * t;
            }
        }
        return tempProfile[tempProfile.length - 1].temp;
    }

    while (steps < maxSteps) {
        steps++;
        var dT_env = 0;

        if (tempProfile) {
            var targetT = getTargetTemp(time);
            var surfT = (T[0] + T[N - 1]) / 2;
            if (targetT !== null && Math.abs(targetT - surfT) > 0.1) {
                dT_env = Math.sign(targetT - surfT) * Math.min(20 * dt, Math.abs(targetT - surfT));
            }
            if (time > tempProfile[tempProfile.length - 1].time && surfT < GM.Material.T_ref + 2) {
                break;
            }
        } else {
            if (phase === 'heating') {
                var surfT = (T[0] + T[N - 1]) / 2;
                if (surfT < annealingTemp - 5) {
                    dT_env = 20 * dt;
                } else {
                    phase = 'holding';
                    holdTimer = 0;
                    for (var i = 0; i < N; i++) T[i] = annealingTemp;
                    for (var i = 0; i < N; i++) {
                        if (Tf[i] < annealingTemp) Tf[i] = annealingTemp - 30;
                    }
                }
            } else if (phase === 'holding') {
                holdTimer += dt;
                for (var i = 0; i < N; i++) T[i] = annealingTemp;
                if (holdTimer >= holdingTime) {
                    phase = 'cooling';
                    for (var i = 0; i < N; i++) T[i] = annealingTemp;
                }
            } else if (phase === 'cooling') {
                var surfT = (T[0] + T[N - 1]) / 2;
                if (surfT > GM.Material.T_ref + 1) {
                    dT_env = -coolRateKperS * dt;
                } else {
                    break;
                }
            }
        }

        var r = alpha_th * dt / (dx * dx);
        if (phase !== 'holding' || tempProfile) {
            GM.Thermal.solve(T, dT_env, r, N, T_new);
            var tmp = T; T = T_new; T_new = tmp;
        }

        GM.Structural.evolve(T, Tf, dt, N);
        var eps_avg = GM.Structural.freeStrain(T, Tf, N, eps_free);
        GM.Viscoelastic.evolve(T, stress, eps_avg, eps_free, dt, N, sigma_el, stressK);

        var curMax = GM.Diagnostics.computeMaxStress(stress, N);
        if (curMax > peakStress) peakStress = curMax;

        time += dt;
    }

    return {
        finalStress: Array.from(stress),
        finalT: Array.from(T),
        finalTf: Array.from(Tf),
        maxStress: GM.Diagnostics.computeMaxStress(stress, N),
        surfaceStress: GM.Diagnostics.computeSurfaceStress(stress, N),
        centerStress: GM.Diagnostics.computeCenterStress(stress, N),
        peakStress: peakStress,
        OPD: GM.Diagnostics.computeOPD(stress, thickness, N),
        time: time
    };
}

module.exports = {
    GM,
    runAnnealingSimulation
};
