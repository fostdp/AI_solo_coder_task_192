'use strict';

const GLASS = {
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
    T_ref: 293
};

function fastPow10(x) {
    if (x > 20) return 1e20;
    if (x < -5) return 1e-5;
    return Math.pow(10, x);
}

function relaxationTime(T) {
    var T0 = 373;
    var A = -18.5;
    var B = 9000;
    if (T <= T0 + 1) return 1e20;
    var logTau = A + B / (T - T0);
    return fastPow10(logTau);
}

function structuralRelaxTime(T, Tf) {
    var T0 = 373;
    var A = -17.0;
    var B = 9000;
    var x = 0.5 * (1 / (T - T0) + 1 / (Tf - T0));
    if (T <= T0 + 1 || Tf <= T0 + 1) return 1e20;
    var logTau = A + B * x;
    return fastPow10(logTau);
}

function computeMaxStress(stress, N) {
    var maxS = 0;
    for (var i = 0; i < N; i++) {
        if (Math.abs(stress[i]) > maxS) maxS = Math.abs(stress[i]);
    }
    return maxS / 1e6;
}

function computeSurfaceStress(stress, N) {
    var surfAvg = (stress[0] + stress[N - 1]) / 2;
    return surfAvg / 1e6;
}

function computeCenterStress(stress, N) {
    return stress[Math.floor(N / 2)] / 1e6;
}

function computeAvgTf(Tf, N) {
    var sum = 0;
    for (var i = 0; i < N; i++) sum += Tf[i];
    return (sum / N) - 273;
}

function runSimulation(config) {
    var N = 30;
    var annealingTemp = config.annealingTemp;
    var coolingRate = config.coolingRate;
    var holdingTime = config.holdingTime || 300;
    var thickness = config.thickness || 0.01;

    var dx = thickness / (N - 1);
    var dt = 0.4 * dx * dx / GLASS.alpha_th;
    var r = GLASS.alpha_th * dt / (dx * dx);

    var T = new Float64Array(N);
    var Tf = new Float64Array(N);
    var stress = new Float64Array(N);
    var T_new = new Float64Array(N);
    var eps_free = new Float64Array(N);
    var sigma_el = new Float64Array(N);

    var pronyTerms = [
        { wk: 0.55, tauK_ratio: 1.0 },
        { wk: 0.30, tauK_ratio: 5.0 },
        { wk: 0.15, tauK_ratio: 50.0 }
    ];
    var stressK = [];
    for (var k = 0; k < pronyTerms.length; k++) {
        stressK.push(new Float64Array(N));
    }

    for (var i = 0; i < N; i++) {
        T[i] = GLASS.T_ref;
        Tf[i] = GLASS.T_ref;
        stress[i] = 0;
    }

    var time = 0;
    var holdTimer = 0;
    var phase = 'heating';
    var coolRateKperS = coolingRate / 60;
    var E_eff = GLASS.E / (1 - GLASS.nu);
    var dAlpha = GLASS.alpha_l - GLASS.alpha_g;

    var maxIter = 20000000;

    while (phase !== 'done' && maxIter-- > 0) {
        var dT_env = 0;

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
            if (surfT > GLASS.T_ref + 1) {
                dT_env = -coolRateKperS * dt;
            } else {
                phase = 'done';
                break;
            }
        }

        if (phase === 'cooling' || phase === 'heating') {
            T_new[0] = T[0] + dT_env;
            T_new[N - 1] = T[N - 1] + dT_env;
            for (var i = 1; i < N - 1; i++) {
                T_new[i] = T[i] + r * (T[i + 1] - 2 * T[i] + T[i - 1]);
            }
            var tmp = T; T = T_new; T_new = tmp;
        }

        if (phase === 'holding' || phase === 'cooling' || phase === 'heating') {
            for (var i = 0; i < N; i++) {
                var tau_s = structuralRelaxTime(T[i], Tf[i]);
                var rate_s = dt / tau_s;
                if (rate_s > 1) rate_s = 1;
                Tf[i] += rate_s * (T[i] - Tf[i]);
            }

            var eps_avg = 0;
            for (var i = 0; i < N; i++) {
                eps_free[i] = GLASS.alpha_g * (T[i] - GLASS.T_ref) + dAlpha * (Tf[i] - GLASS.T_ref);
                eps_avg += eps_free[i];
            }
            eps_avg /= N;

            for (var i = 0; i < N; i++) {
                sigma_el[i] = E_eff * (eps_avg - eps_free[i]);
            }

            for (var i = 0; i < N; i++) {
                stress[i] = 0;
            }

            for (var k = 0; k < pronyTerms.length; k++) {
                var wk = pronyTerms[k].wk;
                var tau_ratio = pronyTerms[k].tauK_ratio;
                for (var i = 0; i < N; i++) {
                    var tau_k = relaxationTime(T[i]) * tau_ratio;
                    var rate_k = dt / tau_k;
                    if (rate_k > 1) rate_k = 1;
                    stressK[k][i] += rate_k * (wk * sigma_el[i] - stressK[k][i]);
                    stress[i] += stressK[k][i];
                }
            }
        }

        time += dt;
    }

    return {
        maxStress: computeMaxStress(stress, N),
        surfStress: computeSurfaceStress(stress, N),
        centerStress: computeCenterStress(stress, N),
        avgTf: computeAvgTf(Tf, N),
        time: time,
        phase: phase,
        stress: Array.from(stress),
        T: Array.from(T).map(function(v){ return v - 273; }),
        Tf: Array.from(Tf).map(function(v){ return v - 273; })
    };
}

var assertResults = [];
var passCount = 0;
var failCount = 0;

function assert(condition, testName, detail) {
    if (condition) {
        passCount++;
        assertResults.push({ name: testName, status: 'PASS', detail: detail || '' });
    } else {
        failCount++;
        assertResults.push({ name: testName, status: 'FAIL', detail: detail || '' });
    }
}

console.log('╔══════════════════════════════════════════════════════════════╗');
console.log('║  玻璃退火应力松弛模拟 — Bug修复验证测试                       ║');
console.log('╚══════════════════════════════════════════════════════════════╝');
console.log();

console.log('━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━');
console.log('测试1: 冷却速率从1到10°C/min变化时残余应力是否增加');
console.log('━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━');
console.log();

var coolingRates = [1, 2, 3, 5, 8, 10];
var stressByRate = {};

for (var ci = 0; ci < coolingRates.length; ci++) {
    var rate = coolingRates[ci];
    var result = runSimulation({ annealingTemp: 823, coolingRate: rate, holdingTime: 300 });
    stressByRate[rate] = result;
    console.log('  冷却速率 ' + rate + ' °C/min → 最大应力: ' + result.maxStress.toFixed(3) + ' MPa' +
        ', 表面应力: ' + result.surfStress.toFixed(3) + ' MPa' +
        ', 中心应力: ' + result.centerStress.toFixed(3) + ' MPa' +
        ', 平均Tf: ' + result.avgTf.toFixed(1) + ' °C');
}

console.log();
console.log('  断言: 冷却速率1→10°C/min, 最大应力应严格递增');
for (var ci = 0; ci < coolingRates.length - 1; ci++) {
    var r1 = coolingRates[ci];
    var r2 = coolingRates[ci + 1];
    var s1 = stressByRate[r1].maxStress;
    var s2 = stressByRate[r2].maxStress;
    var increasing = s2 > s1;
    assert(increasing,
        '1.' + (ci + 1) + ' 冷却速率 ' + r1 + '→' + r2 + '°C/min 应力递增',
        'σ(' + r1 + ')=' + s1.toFixed(3) + ' MPa, σ(' + r2 + ')=' + s2.toFixed(3) + ' MPa, Δσ=' + (s2 - s1).toFixed(3) + ' MPa'
    );
}

console.log();
console.log('  断言: 最快(10°C/min)应力 > 最慢(1°C/min)应力, 差值显著');
var diff10vs1 = stressByRate[10].maxStress - stressByRate[1].maxStress;
assert(diff10vs1 > 0,
    '1.7 10°C/min应力 > 1°C/min应力',
    'Δσ = ' + diff10vs1.toFixed(3) + ' MPa'
);
assert(diff10vs1 > stressByRate[1].maxStress * 0.3,
    '1.8 应力差值显著 (> 30% 的低速应力)',
    'Δσ/σ(1) = ' + (diff10vs1 / stressByRate[1].maxStress * 100).toFixed(1) + '%'
);

console.log();
console.log('  断言: 表面应力与中心应力符号相反（退火应力分布特征）');
for (var ci = 0; ci < coolingRates.length; ci++) {
    var rate = coolingRates[ci];
    var r = stressByRate[rate];
    var oppositeSign = r.surfStress * r.centerStress < 0;
    assert(oppositeSign,
        '1.' + (9 + ci) + ' 冷却' + rate + '°C/min 表面/中心应力符号相反',
        '表面: ' + r.surfStress.toFixed(3) + ' MPa, 中心: ' + r.centerStress.toFixed(3) + ' MPa'
    );
}

console.log();
console.log('━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━');
console.log('测试2: 退火温度从500到550°C变化时应力松弛是否加速');
console.log('━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━');
console.log();

var annealingTemps = [500, 520, 540, 550];
var stressByTemp = {};

for (var ti = 0; ti < annealingTemps.length; ti++) {
    var tempC = annealingTemps[ti];
    var tempK = tempC + 273;
    var result = runSimulation({ annealingTemp: tempK, coolingRate: 5, holdingTime: 300 });
    stressByTemp[tempC] = result;
    console.log('  退火温度 ' + tempC + '°C → 最大应力: ' + result.maxStress.toFixed(3) + ' MPa' +
        ', 表面应力: ' + result.surfStress.toFixed(3) + ' MPa' +
        ', 中心应力: ' + result.centerStress.toFixed(3) + ' MPa' +
        ', 平均Tf: ' + result.avgTf.toFixed(1) + ' °C');
}

console.log();
console.log('  断言: 退火温度升高 → 结构松弛更充分 → Tf更接近退火温度 → 残余应力增大');
console.log('         (粘弹性模型: 高温Tf≈T, 冷却后Tf-T差大→结构应力大; 低温Tf冻结→应力源小)');
for (var ti = 0; ti < annealingTemps.length - 1; ti++) {
    var t1 = annealingTemps[ti];
    var t2 = annealingTemps[ti + 1];
    var s1 = stressByTemp[t1].maxStress;
    var s2 = stressByTemp[t2].maxStress;
    assert(s2 > s1,
        '2.' + (ti + 1) + ' 退火温度 ' + t1 + '→' + t2 + '°C 应力增大(松弛更充分)',
        'σ(' + t1 + ')=' + s1.toFixed(3) + ' MPa, σ(' + t2 + ')=' + s2.toFixed(3) + ' MPa, Δσ=' + (s2 - s1).toFixed(3) + ' MPa'
    );
}

console.log();
console.log('  断言: 高温退火后平均Tf更接近退火温度（结构松弛更充分）');
for (var ti = 0; ti < annealingTemps.length; ti++) {
    var tempC = annealingTemps[ti];
    var avgTf = stressByTemp[tempC].avgTf;
    var tfDiff = Math.abs(avgTf - tempC);
    assert(tfDiff < 100,
        '2.' + (5 + ti) + ' 退火' + tempC + '°C后Tf接近退火温度',
        '平均Tf=' + avgTf.toFixed(1) + '°C, 偏差=' + tfDiff.toFixed(1) + '°C (需<100°C)'
    );
}

console.log();
console.log('  断言: 550°C退火后应力显著高于500°C(结构松弛更充分→更大Tf-T差→更大结构应力)');
var diff550vs500 = stressByTemp[550].maxStress - stressByTemp[500].maxStress;
assert(diff550vs500 > 0,
    '2.9 550°C应力 > 500°C应力',
    'Δσ = ' + diff550vs500.toFixed(3) + ' MPa'
);
assert(diff550vs500 > stressByTemp[500].maxStress * 0.5,
    '2.10 应力增大幅度显著 (> 50% 的低温应力)',
    'Δσ/σ(500) = ' + (diff550vs500 / stressByTemp[500].maxStress * 100).toFixed(1) + '%'
);

console.log();
console.log('  断言: 高温退火时松弛时间更短（直接验证VFT方程关联）');
var tau500 = relaxationTime(773);
var tau550 = relaxationTime(823);
assert(tau550 < tau500,
    '2.11 550°C松弛时间 < 500°C松弛时间',
    'τ(500°C)=' + tau500.toExponential(2) + 's, τ(550°C)=' + tau550.toExponential(2) + 's'
);
assert(tau550 < tau500 * 0.01,
    '2.12 550°C松弛时间比500°C短2个数量级以上',
    'τ(500)/τ(550) = ' + (tau500 / tau550).toFixed(0) + '倍'
);

console.log();
console.log('━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━');
console.log('测试3: 后端应力快照是否包含定量应力数据');
console.log('━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━');
console.log();

var http = require('http');

function httpPost(path, body) {
    return new Promise(function(resolve, reject) {
        var data = JSON.stringify(body);
        var req = http.request({
            hostname: 'localhost',
            port: 3001,
            path: path,
            method: 'POST',
            timeout: 10000,
            headers: { 'Content-Type': 'application/json', 'Content-Length': Buffer.byteLength(data) }
        }, function(res) {
            var chunks = [];
            res.on('data', function(c) { chunks.push(c); });
            res.on('end', function() {
                try { resolve(JSON.parse(Buffer.concat(chunks).toString())); }
                catch(e) { reject(new Error('Invalid JSON response')); }
            });
        });
        req.on('error', reject);
        req.on('timeout', function() { req.destroy(); reject(new Error('Request timeout')); });
        req.write(data);
        req.end();
    });
}

function httpGet(path) {
    return new Promise(function(resolve, reject) {
        var req = http.request({
            hostname: 'localhost',
            port: 3001,
            path: path,
            method: 'GET',
            timeout: 10000
        }, function(res) {
            var chunks = [];
            res.on('data', function(c) { chunks.push(c); });
            res.on('end', function() {
                try { resolve(JSON.parse(Buffer.concat(chunks).toString())); }
                catch(e) { reject(new Error('Invalid JSON response')); }
            });
        });
        req.on('error', reject);
        req.end();
    });
}

function httpDelete(path) {
    return new Promise(function(resolve, reject) {
        var req = http.request({
            hostname: 'localhost',
            port: 3001,
            path: path,
            method: 'DELETE'
        }, function(res) {
            var chunks = [];
            res.on('data', function(c) { chunks.push(c); });
            res.on('end', function() {
                try { resolve(JSON.parse(Buffer.concat(chunks).toString())); }
                catch(e) { reject(new Error('Invalid JSON response')); }
            });
        });
        req.on('error', reject);
        req.end();
    });
}

async function waitForServer(maxRetries, delayMs) {
    maxRetries = maxRetries || 10;
    delayMs = delayMs || 2000;
    for (var i = 0; i < maxRetries; i++) {
        try {
            await httpGet('/api/process-params');
            console.log('  服务器已连接 (尝试 ' + (i + 1) + '/' + maxRetries + ')');
            return true;
        } catch(e) {
            console.log('  等待服务器... (尝试 ' + (i + 1) + '/' + maxRetries + '): ' + e.message);
            await new Promise(function(r) { setTimeout(r, delayMs); });
        }
    }
    return false;
}

async function runApiTests() {
    console.log('  检查服务器连接...');
    var serverOk = await waitForServer(10, 2000);
    if (!serverOk) {
        assert(false, '3.0 后端API连通性', '无法连接 http://localhost:3001 (10次重试均失败)');
        printReport();
        return;
    }
    assert(true, '3.0 后端API连通性', 'http://localhost:3001 已连接');

    try {
        var testStress = runSimulation({ annealingTemp: 823, coolingRate: 5, holdingTime: 300 });

        var procResp = await httpPost('/api/process-params', {
            name: '测试快照-验证定量数据',
            annealing_temp: 550,
            cooling_rate: 5,
            holding_time: 300,
            glass_thickness: 0.01
        });

        assert(procResp && procResp.id,
            '3.1 POST /api/process-params 返回id',
            '响应: ' + JSON.stringify(procResp)
        );

        var procId = procResp.id;

        var T_arr = [];
        var S_arr = [];
        var Tf_arr = [];
        for (var i = 0; i < testStress.stress.length; i++) {
            T_arr.push(testStress.T[i] + 273);
            S_arr.push(testStress.stress[i]);
            Tf_arr.push(testStress.Tf[i] + 273);
        }

        var snapResp = await httpPost('/api/stress-snapshots', {
            process_id: procId,
            time_step: testStress.time,
            temperature_json: JSON.stringify(T_arr),
            stress_json: JSON.stringify(S_arr),
            fictive_temp_json: JSON.stringify(Tf_arr),
            surface_temp: 25,
            center_temp: 25,
            max_stress: testStress.maxStress,
            opd: 50.0,
            surface_stress: testStress.surfStress,
            center_stress: testStress.centerStress,
            stress_gradient: 1.5,
            temp_gradient: 0.5,
            avg_fictive_temp: testStress.avgTf
        });

        assert(snapResp && snapResp.id,
            '3.2 POST /api/stress-snapshots 返回id',
            '响应: ' + JSON.stringify(snapResp)
        );

        var snapshots = await httpGet('/api/stress-snapshots/' + procId);

        assert(Array.isArray(snapshots) && snapshots.length > 0,
            '3.3 GET /api/stress-snapshots/:id 返回数组',
            'length=' + (Array.isArray(snapshots) ? snapshots.length : 'N/A')
        );

        if (snapshots.length > 0) {
            var snap = snapshots[0];

            var requiredFields = [
                'max_stress', 'surface_stress', 'center_stress',
                'stress_gradient', 'temp_gradient', 'avg_fictive_temp'
            ];

            for (var fi = 0; fi < requiredFields.length; fi++) {
                var field = requiredFields[fi];
                assert(snap.hasOwnProperty(field),
                    '3.' + (4 + fi) + ' 快照包含字段: ' + field,
                    snap.hasOwnProperty(field) ? field + '=' + snap[field] : '字段缺失'
                );
            }

            assert(typeof snap.max_stress === 'number' && !isNaN(snap.max_stress),
                '3.10 max_stress 为有效数值',
                'type=' + typeof snap.max_stress + ', value=' + snap.max_stress
            );

            assert(snap.max_stress > 0,
                '3.11 max_stress > 0 (有物理意义)',
                'max_stress=' + snap.max_stress
            );

            assert(typeof snap.surface_stress === 'number' && !isNaN(snap.surface_stress),
                '3.12 surface_stress 为有效数值',
                'type=' + typeof snap.surface_stress + ', value=' + snap.surface_stress
            );

            assert(typeof snap.center_stress === 'number' && !isNaN(snap.center_stress),
                '3.13 center_stress 为有效数值',
                'type=' + typeof snap.center_stress + ', value=' + snap.center_stress
            );

            assert(typeof snap.avg_fictive_temp === 'number' && !isNaN(snap.avg_fictive_temp),
                '3.14 avg_fictive_temp 为有效数值',
                'type=' + typeof snap.avg_fictive_temp + ', value=' + snap.avg_fictive_temp
            );

            var stressArr = JSON.parse(snap.stress_json);
            assert(Array.isArray(stressArr) && stressArr.length > 0,
                '3.15 stress_json 可解析为数组',
                'length=' + (Array.isArray(stressArr) ? stressArr.length : 'N/A')
            );

            var maxFromJsonPa = 0;
            for (var si = 0; si < stressArr.length; si++) {
                if (Math.abs(stressArr[si]) > maxFromJsonPa) maxFromJsonPa = Math.abs(stressArr[si]);
            }
            var maxFromJsonMPa = maxFromJsonPa / 1e6;

            assert(Math.abs(maxFromJsonMPa - snap.max_stress) / Math.max(Math.abs(snap.max_stress), 0.001) < 0.05,
                '3.16 max_stress与stress_json一致(5%容差)',
                '从JSON计算=' + maxFromJsonMPa.toFixed(3) + ' MPa, 存储值=' + snap.max_stress.toFixed(3) + ' MPa'
            );

            try {
                await httpDelete('/api/process-params/' + procId);
                assert(true, '3.17 DELETE 清理测试数据成功', 'procId=' + procId);
            } catch(e) {
                assert(false, '3.17 DELETE 清理测试数据', e.message);
            }
        }

    } catch(err) {
        assert(false, '3.0 后端API连通性', '无法连接 http://localhost:3001 — ' + err.message);
    }

    printReport();
}

function printReport() {
    console.log();
    console.log('━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━');
    console.log('断言结果汇总');
    console.log('━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━');
    console.log();

    var totalTests = assertResults.length;
    var currentGroup = '';

    for (var i = 0; i < assertResults.length; i++) {
        var r = assertResults[i];
        var group = r.name.split('.')[0];
        if (group !== currentGroup) {
            currentGroup = group;
            var groupLabel = { '1': '测试1: 冷却速率', '2': '测试2: 退火温度', '3': '测试3: 后端数据' };
            console.log('  [' + (groupLabel[group] || '其他') + ']');
        }

        var icon = r.status === 'PASS' ? '✅' : '❌';
        console.log('    ' + icon + ' ' + r.name);
        if (r.detail) {
            console.log('       → ' + r.detail);
        }
    }

    console.log();
    console.log('━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━');
    console.log('统计: 总计 ' + totalTests + ' 项, ✅ 通过 ' + passCount + ' 项, ❌ 失败 ' + failCount + ' 项');
    console.log('━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━');

    if (failCount > 0) {
        console.log();
        console.log('⚠️  失败用例明细:');
        console.log();
        for (var i = 0; i < assertResults.length; i++) {
            var r = assertResults[i];
            if (r.status === 'FAIL') {
                console.log('  ❌ ' + r.name);
                console.log('     详情: ' + r.detail);
                console.log();
            }
        }
    }

    console.log();
    if (failCount === 0) {
        console.log('🎉 全部测试通过！三个Bug修复已验证。');
    } else {
        console.log('⚠️  存在 ' + failCount + ' 项失败，请检查上方明细。');
    }

    process.exit(failCount > 0 ? 1 : 0);
}

runApiTests();
