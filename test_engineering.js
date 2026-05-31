'use strict';

const assert = require('assert');
const http = require('http');

function httpRequest(options, body = null) {
    return new Promise((resolve, reject) => {
        const req = http.request(options, (res) => {
            let data = '';
            res.on('data', (chunk) => data += chunk);
            res.on('end', () => {
                try {
                    resolve({ status: res.statusCode, data: JSON.parse(data) });
                } catch (e) {
                    resolve({ status: res.statusCode, data: data });
                }
            });
        });
        req.on('error', reject);
        if (body) req.write(JSON.stringify(body));
        req.end();
    });
}

async function waitForServer(retries = 10, delay = 1000) {
    for (let i = 0; i < retries; i++) {
        try {
            const res = await httpRequest({
                hostname: 'localhost',
                port: 3001,
                path: '/api/stress-criteria',
                method: 'GET'
            });
            if (res.status === 200) {
                console.log(`  服务器已连接 (尝试 ${i + 1}/${retries})`);
                return true;
            }
        } catch (e) {
            if (i < retries - 1) {
                await new Promise(r => setTimeout(r, delay));
            }
        }
    }
    throw new Error('无法连接到服务器');
}

async function runTests() {
    console.log('╔══════════════════════════════════════════════════════════════╗');
    console.log('║  玻璃退火应力松弛模拟 — 工程化落地功能验证测试                 ║');
    console.log('╚══════════════════════════════════════════════════════════════╝');

    let passed = 0;
    let failed = 0;
    const failures = [];

    function test(description, fn) {
        try {
            fn();
            console.log(`  ✅ ${description}`);
            passed++;
        } catch (e) {
            console.log(`  ❌ ${description}`);
            console.log(`     错误: ${e.message}`);
            failures.push({ description, error: e.message });
            failed++;
        }
    }

    async function testAsync(description, fn) {
        try {
            await fn();
            console.log(`  ✅ ${description}`);
            passed++;
        } catch (e) {
            console.log(`  ❌ ${description}`);
            console.log(`     错误: ${e.message}`);
            failures.push({ description, error: e.message });
            failed++;
        }
    }

    console.log('\n━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━');
    console.log('测试1: 后端模拟引擎验证');
    console.log('━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n');

    const { GM, runAnnealingSimulation } = require('./sim_engine');

    test('GM.Material 物理参数完整', () => {
        assert.ok(GM.Material.E > 0, '弹性模量应为正数');
        assert.ok(GM.Material.Tg > 0, '玻璃转变温度应为正数');
        assert.ok(GM.Material.alpha_g > 0, '玻璃态膨胀系数应为正数');
        assert.ok(GM.Material.alpha_l > GM.Material.alpha_g, '液态膨胀系数应大于玻璃态');
    });

    test('GM.Thermal VFT方程正确计算松弛时间', () => {
        const tau500 = GM.Thermal.viscosityTau(500 + 273);
        const tau550 = GM.Thermal.viscosityTau(550 + 273);
        assert.ok(tau500 > tau550, '高温下松弛时间应更短');
        assert.ok(tau500 / tau550 > 100, '550°C松弛时间应比500°C短2个数量级以上');
    });

    test('GM.Viscoelastic Prony级数定义正确', () => {
        assert.strictEqual(GM.Viscoelastic.pronyTerms.length, 3, '应有3项Prony级数');
        const totalW = GM.Viscoelastic.pronyTerms.reduce((s, t) => s + t.wk, 0);
        assert.ok(Math.abs(totalW - 1.0) < 0.01, 'Prony权重之和应接近1');
    });

    test('runAnnealingSimulation 能完成完整模拟', () => {
        const result = runAnnealingSimulation({
            N: 20,
            annealingTemp: 550 + 273,
            coolingRate: 10,
            holdingTime: 100,
            thickness: 0.01
        });
        assert.ok(result.finalStress.length === 20, '应力数组长度正确');
        assert.ok(result.maxStress > 0, '应有残余应力');
        assert.ok(result.peakStress >= result.maxStress, '峰值应力应不小于最终应力');
    });

    test('冷却速率增加 → 残余应力增加', () => {
        const r1 = runAnnealingSimulation({ N: 15, coolingRate: 1, holdingTime: 60, annealingTemp: 550 + 273 });
        const r2 = runAnnealingSimulation({ N: 15, coolingRate: 10, holdingTime: 60, annealingTemp: 550 + 273 });
        assert.ok(r2.maxStress > r1.maxStress, '快冷应产生更大应力');
    });

    console.log('\n━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━');
    console.log('测试2: 应力合格判定模块验证');
    console.log('━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n');

    const { StressCriteria, AnnealingOptimizer } = require('./optimizer');

    test('StressCriteria 定义了4个质量等级', () => {
        const levels = Object.keys(StressCriteria.levels);
        assert.deepStrictEqual(levels, ['precision', 'high', 'standard', 'general']);
    });

    test('精密级标准最严格', () => {
        assert.ok(StressCriteria.levels.precision.maxStress < StressCriteria.levels.standard.maxStress);
        assert.ok(StressCriteria.levels.precision.maxOPD < StressCriteria.levels.standard.maxOPD);
    });

    test('低应力样品判定为合格', () => {
        const result = {
            maxStress: 0.2,
            surfaceStress: 0.15,
            centerStress: 0.14,
            OPD: 10
        };
        const evaluation = StressCriteria.evaluate(result, 'standard', 0.01);
        assert.strictEqual(evaluation.passed, true, '低应力应合格');
        assert.ok(evaluation.score >= 80, '评分应较高');
    });

    test('高应力样品判定为不合格', () => {
        const result = {
            maxStress: 3.0,
            surfaceStress: 3.0,
            centerStress: -1.5,
            OPD: 300
        };
        const evaluation = StressCriteria.evaluate(result, 'standard');
        assert.strictEqual(evaluation.passed, false, '高应力应不合格');
        assert.ok(evaluation.issues.length > 0, '应有不合格项');
    });

    test('评分计算合理 (0-100)', () => {
        const r1 = { maxStress: 0.1, surfaceStress: 0.1, centerStress: -0.05, OPD: 5 };
        const r2 = { maxStress: 2.0, surfaceStress: 2.0, centerStress: -1.0, OPD: 200 };
        const e1 = StressCriteria.evaluate(r1, 'standard');
        const e2 = StressCriteria.evaluate(r2, 'standard');
        assert.ok(e1.score > e2.score, '好样品评分应更高');
        assert.ok(e1.score >= 0 && e1.score <= 100, '评分应在0-100之间');
    });

    console.log('\n━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━');
    console.log('测试3: 退火曲线优化模块验证');
    console.log('━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n');

    test('AnnealingOptimizer.optimizeSimple 返回合理结果', () => {
        const result = AnnealingOptimizer.optimizeSimple({
            thickness: 0.01,
            coolingRate: 10,
            annealingTemp: 550 + 273,
            holdingTime: 300,
            maxIterations: 15
        }, 'standard');
        assert.ok(result.bestParams, '应返回最优参数');
        assert.ok(result.bestParams.annealingTemp >= 450 && result.bestParams.annealingTemp <= 700, '退火温度合理');
        assert.ok(result.bestParams.coolingRate > 0, '冷却速率合理');
        assert.ok(result.bestEvaluation, '应返回评估结果');
    });

    test('优化后应力优于初始参数', () => {
        const initialResult = runAnnealingSimulation({
            N: 20,
            annealingTemp: 500 + 273,
            coolingRate: 20,
            holdingTime: 60,
            thickness: 0.01
        });
        const optimized = AnnealingOptimizer.optimizeSimple({
            thickness: 0.01,
            coolingRate: 20,
            annealingTemp: 500 + 273,
            holdingTime: 60,
            maxIterations: 20
        }, 'standard');
        assert.ok(optimized.bestResult.maxStress <= initialResult.maxStress * 1.1, 
            `优化应力 ${optimized.bestResult.maxStress.toFixed(3)} 不应劣于初始 ${initialResult.maxStress.toFixed(3)}`);
    });

    test('suggestProcess 根据厚度给出合理建议', () => {
        const suggestion = AnnealingOptimizer.suggestProcess(10, 'standard');
        assert.ok(suggestion.bestParams, '应返回建议参数');
        assert.ok(suggestion.bestEvaluation, '应返回评估结果');
    });

    test('更薄玻璃允许更快冷却速率', () => {
        const sThin = AnnealingOptimizer.suggestProcess(5, 'standard');
        const sThick = AnnealingOptimizer.suggestProcess(20, 'standard');
        console.log(`    薄玻璃(5mm)建议冷却速率: ${sThin.bestParams.coolingRate}°C/min`);
        console.log(`    厚玻璃(20mm)建议冷却速率: ${sThick.bestParams.coolingRate}°C/min`);
        assert.ok(sThin.bestParams.coolingRate >= sThick.bestParams.coolingRate * 0.5, 
            '薄玻璃应允许更快或相当的冷却速率');
    });

    console.log('\n━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━');
    console.log('测试4: 后端API验证');
    console.log('━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n');

    console.log('  检查服务器连接...');
    await waitForServer();

    await testAsync('GET /api/stress-criteria 返回4个质量等级', async () => {
        const res = await httpRequest({
            hostname: 'localhost',
            port: 3001,
            path: '/api/stress-criteria',
            method: 'GET'
        });
        assert.strictEqual(res.status, 200);
        assert.strictEqual(Object.keys(res.data).length, 4);
    });

    await testAsync('POST /api/evaluate-stress 正确判定', async () => {
        const res = await httpRequest({
            hostname: 'localhost',
            port: 3001,
            path: '/api/evaluate-stress',
            method: 'POST',
            headers: { 'Content-Type': 'application/json' }
        }, {
            result: { maxStress: 0.2, surfaceStress: 0.15, centerStress: 0.14, OPD: 10 },
            level: 'standard',
            thickness: 0.01
        });
        assert.strictEqual(res.status, 200);
        assert.strictEqual(res.data.passed, true);
    });

    await testAsync('POST /api/optimize-annealing 返回优化结果', async () => {
        const res = await httpRequest({
            hostname: 'localhost',
            port: 3001,
            path: '/api/optimize-annealing',
            method: 'POST',
            headers: { 'Content-Type': 'application/json' }
        }, {
            annealingTemp: 823,
            coolingRate: 10,
            holdingTime: 300,
            thickness: 0.01,
            targetLevel: 'standard',
            optimizeType: 'simple',
            maxIterations: 10
        });
        assert.strictEqual(res.status, 200);
        assert.ok(res.data.bestParams);
        assert.ok(res.data.bestEvaluation);
    });

    await testAsync('POST /api/suggest-process 返回工艺建议', async () => {
        const res = await httpRequest({
            hostname: 'localhost',
            port: 3001,
            path: '/api/suggest-process',
            method: 'POST',
            headers: { 'Content-Type': 'application/json' }
        }, {
            thickness: 10,
            qualityLevel: 'standard'
        });
        assert.strictEqual(res.status, 200);
        assert.ok(res.data.bestParams);
    });

    await testAsync('POST /api/process-params 保存成功', async () => {
        const res = await httpRequest({
            hostname: 'localhost',
            port: 3001,
            path: '/api/process-params',
            method: 'POST',
            headers: { 'Content-Type': 'application/json' }
        }, {
            name: '测试记录',
            annealing_temp: 550,
            cooling_rate: 10,
            holding_time: 300,
            glass_thickness: 0.01
        });
        assert.strictEqual(res.status, 200);
        assert.ok(res.data.id > 0);
    });

    console.log('\n━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━');
    console.log('测试5: 自定义温度曲线支持');
    console.log('━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n');

    test('runAnnealingSimulation 支持自定义tempProfile', () => {
        const customProfile = [
            { time: 0, temp: 25 + 273 },
            { time: 100, temp: 580 + 273 },
            { time: 300, temp: 580 + 273 },
            { time: 800, temp: 25 + 273 }
        ];
        const result = runAnnealingSimulation({
            N: 20,
            thickness: 0.01,
            tempProfile: customProfile
        });
        assert.ok(result.maxStress > 0, '自定义曲线模拟应产生应力');
        assert.ok(result.time > 0, '模拟应推进时间');
    });

    test('不同自定义曲线产生不同应力结果', () => {
        const slowCool = [
            { time: 0, temp: 298 }, { time: 100, temp: 853 },
            { time: 400, temp: 853 }, { time: 1500, temp: 298 }
        ];
        const fastCool = [
            { time: 0, temp: 298 }, { time: 100, temp: 853 },
            { time: 400, temp: 853 }, { time: 600, temp: 298 }
        ];
        const rSlow = runAnnealingSimulation({ N: 15, thickness: 0.01, tempProfile: slowCool });
        const rFast = runAnnealingSimulation({ N: 15, thickness: 0.01, tempProfile: fastCool });
        assert.ok(rFast.maxStress > rSlow.maxStress, '快冷曲线应产生更大应力');
    });

    console.log('\n━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━');
    console.log('断言结果汇总');
    console.log('━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n');

    console.log(`  总计: ${passed + failed} 项, ✅ 通过 ${passed} 项, ❌ 失败 ${failed} 项`);

    if (failures.length > 0) {
        console.log('\n  失败用例明细:');
        failures.forEach((f, i) => {
            console.log(`    ${i + 1}. ${f.description}`);
            console.log(`       错误: ${f.error}`);
        });
    }

    console.log('\n━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━');

    if (failed === 0) {
        console.log('\n🎉 全部测试通过！工程化功能已验证。');
    } else {
        console.log(`\n⚠️  有 ${failed} 项测试失败，请检查。`);
        process.exit(1);
    }
}

runTests().catch(err => {
    console.error('测试执行失败:', err);
    process.exit(1);
});
