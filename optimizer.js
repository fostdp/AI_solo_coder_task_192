'use strict';

const { GM, runAnnealingSimulation } = require('./sim_engine');

const StressCriteria = {
    levels: {
        precision: {
            name: '精密级',
            maxStress: 0.3,
            maxOPD: 20,
            maxGradient: 0.1
        },
        high: {
            name: '高级',
            maxStress: 0.5,
            maxOPD: 50,
            maxGradient: 0.2
        },
        standard: {
            name: '标准级',
            maxStress: 1.0,
            maxOPD: 100,
            maxGradient: 0.3
        },
        general: {
            name: '普通级',
            maxStress: 2.0,
            maxOPD: 200,
            maxGradient: 0.5
        }
    },

    evaluate: function(result, level = 'standard', thickness = 0.01) {
        const criteria = this.levels[level] || this.levels.standard;
        const issues = [];
        let passed = true;

        if (result.maxStress > criteria.maxStress) {
            passed = false;
            issues.push({
                type: 'maxStress',
                message: `最大应力 ${result.maxStress.toFixed(2)} MPa 超过限值 ${criteria.maxStress} MPa`,
                severity: 'error'
            });
        } else if (result.maxStress > criteria.maxStress * 0.8) {
            issues.push({
                type: 'maxStress',
                message: `最大应力 ${result.maxStress.toFixed(2)} MPa 接近限值 ${criteria.maxStress} MPa`,
                severity: 'warning'
            });
        }

        if (result.OPD > criteria.maxOPD) {
            passed = false;
            issues.push({
                type: 'OPD',
                message: `光程差 ${result.OPD.toFixed(1)} nm 超过限值 ${criteria.maxOPD} nm`,
                severity: 'error'
            });
        }

        const gradient = Math.abs(result.surfaceStress - result.centerStress) / (thickness / 2) / 1000;
        if (gradient > criteria.maxGradient) {
            passed = false;
            issues.push({
                type: 'gradient',
                message: `应力梯度 ${gradient.toFixed(3)} MPa/mm 超过限值 ${criteria.maxGradient} MPa/mm`,
                severity: 'error'
            });
        }

        return {
            passed: passed,
            level: criteria.name,
            criteria: criteria,
            result: {
                maxStress: result.maxStress,
                surfaceStress: result.surfaceStress,
                centerStress: result.centerStress,
                OPD: result.OPD,
                gradient: gradient
            },
            issues: issues,
            score: this.calculateScore(result, criteria, thickness)
        };
    },

    calculateScore: function(result, criteria, thickness = 0.01) {
        const stressScore = Math.max(0, 100 - (result.maxStress / criteria.maxStress) * 50);
        const opdScore = Math.max(0, 100 - (result.OPD / criteria.maxOPD) * 30);
        const gradient = Math.abs(result.surfaceStress - result.centerStress) / (thickness / 2) / 1000;
        const gradScore = Math.max(0, 100 - (gradient / criteria.maxGradient) * 20);
        return Math.round((stressScore + opdScore + gradScore) / 3);
    }
};

const AnnealingOptimizer = {
    defaultBounds: {
        annealingTemp: { min: 723, max: 973, step: 5 },
        coolingRate: { min: 0.5, max: 30, step: 0.5 },
        holdingTime: { min: 60, max: 1800, step: 30 }
    },

    optimizeSimple: function(params, targetLevel = 'standard') {
        const bounds = Object.assign({}, this.defaultBounds, params.bounds || {});
        const thickness = params.thickness || 0.01;
        const N = params.N || 30;

        let bestResult = null;
        let bestParams = null;
        let bestScore = -1;
        let iterations = 0;
        const maxIterations = params.maxIterations || 50;

        let currentParams = {
            annealingTemp: params.annealingTemp || 823,
            coolingRate: params.coolingRate || 10,
            holdingTime: params.holdingTime || 300
        };

        const paramKeys = ['annealingTemp', 'coolingRate', 'holdingTime'];
        let learningRate = 1.0;

        while (iterations < maxIterations) {
            iterations++;
            const result = runAnnealingSimulation({
                N: N,
                annealingTemp: currentParams.annealingTemp,
                coolingRate: currentParams.coolingRate,
                holdingTime: currentParams.holdingTime,
                thickness: thickness
            });

            const evaluation = StressCriteria.evaluate(result, targetLevel);
            const score = evaluation.score;

            if (score > bestScore) {
                bestScore = score;
                bestResult = result;
                bestParams = Object.assign({}, currentParams);
            }

            if (evaluation.passed && score > 95) {
                break;
            }

            let improved = false;
            for (const key of paramKeys) {
                const original = currentParams[key];
                const step = bounds[key].step * learningRate;

                const directions = [step, -step];
                for (const dir of directions) {
                    const testValue = Math.max(bounds[key].min, Math.min(bounds[key].max, original + dir));
                    if (Math.abs(testValue - original) < 0.001) continue;

                    const testParams = Object.assign({}, currentParams, { [key]: testValue });
                    const testResult = runAnnealingSimulation({
                        N: N,
                        annealingTemp: testParams.annealingTemp,
                        coolingRate: testParams.coolingRate,
                        holdingTime: testParams.holdingTime,
                        thickness: thickness
                    });
                    const testEval = StressCriteria.evaluate(testResult, targetLevel);

                    if (testEval.score > score) {
                        currentParams[key] = testValue;
                        improved = true;
                        break;
                    }
                }
                if (improved) break;
            }

            if (!improved) {
                learningRate *= 0.5;
                if (learningRate < 0.1) break;
            }
        }

        return {
            bestParams: {
                annealingTemp: Math.round(bestParams.annealingTemp - 273),
                coolingRate: Number(bestParams.coolingRate.toFixed(1)),
                holdingTime: Math.round(bestParams.holdingTime)
            },
            bestResult: bestResult,
            bestEvaluation: StressCriteria.evaluate(bestResult, targetLevel),
            iterations: iterations,
            targetLevel: targetLevel
        };
    },

    optimizeProfile: function(params, targetLevel = 'standard') {
        const thickness = params.thickness || 0.01;
        const N = params.N || 20;
        const maxIterations = params.maxIterations || 30;

        const Tg = GM.Material.Tg;
        let profile = [
            { time: 0, temp: GM.Material.T_ref },
            { time: 200, temp: Tg + 30 },
            { time: 500, temp: Tg + 30 },
            { time: 1200, temp: Tg - 80 },
            { time: 1800, temp: GM.Material.T_ref }
        ];

        let bestResult = null;
        let bestProfile = JSON.parse(JSON.stringify(profile));
        let bestScore = -1;

        for (let iter = 0; iter < maxIterations; iter++) {
            const result = runAnnealingSimulation({
                N: N,
                thickness: thickness,
                tempProfile: profile
            });

            const evaluation = StressCriteria.evaluate(result, targetLevel);
            const score = evaluation.score;

            if (score > bestScore) {
                bestScore = score;
                bestResult = result;
                bestProfile = JSON.parse(JSON.stringify(profile));
            }

            if (evaluation.passed && score > 95) break;

            for (let i = 1; i < profile.length - 1; i++) {
                const originalTemp = profile[i].temp;
                const delta = (Math.random() - 0.5) * 30;
                profile[i].temp = Math.max(373, Math.min(1073, originalTemp + delta));
            }
        }

        return {
            bestProfile: bestProfile.map(p => ({
                time: Math.round(p.time),
                temp: Math.round(p.temp - 273)
            })),
            bestResult: bestResult,
            bestEvaluation: StressCriteria.evaluate(bestResult, targetLevel),
            iterations: maxIterations,
            targetLevel: targetLevel
        };
    },

    suggestProcess: function(glassThickness, qualityLevel = 'standard') {
        const thickness = glassThickness / 1000;
        const baseCoolingRate = Math.max(0.5, 15 - thickness * 500);
        const baseHoldingTime = Math.max(120, 200 + thickness * 10000);

        const result = this.optimizeSimple({
            thickness: thickness,
            coolingRate: baseCoolingRate,
            holdingTime: baseHoldingTime,
            maxIterations: 40
        }, qualityLevel);

        return result;
    }
};

module.exports = {
    StressCriteria,
    AnnealingOptimizer
};
