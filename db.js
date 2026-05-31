const initSqlJs = require('sql.js');
const fs = require('fs');
const path = require('path');

const DB_PATH = path.join(__dirname, 'data', 'glass_annealing.db');

let db = null;

async function initDatabase() {
    const dir = path.dirname(DB_PATH);
    if (!fs.existsSync(dir)) {
        fs.mkdirSync(dir, { recursive: true });
    }

    const SQL = await initSqlJs();

    if (fs.existsSync(DB_PATH)) {
        const buffer = fs.readFileSync(DB_PATH);
        db = new SQL.Database(buffer);
    } else {
        db = new SQL.Database();
    }

    db.run(`
        CREATE TABLE IF NOT EXISTS process_params (
            id INTEGER PRIMARY KEY AUTOINCREMENT,
            name TEXT NOT NULL,
            annealing_temp REAL NOT NULL,
            cooling_rate REAL NOT NULL,
            holding_time REAL NOT NULL DEFAULT 300,
            glass_thickness REAL NOT NULL DEFAULT 0.01,
            created_at TEXT DEFAULT (datetime('now', 'localtime'))
        )
    `);

    db.run(`
        CREATE TABLE IF NOT EXISTS stress_snapshots (
            id INTEGER PRIMARY KEY AUTOINCREMENT,
            process_id INTEGER NOT NULL,
            time_step REAL NOT NULL,
            temperature_json TEXT NOT NULL,
            stress_json TEXT NOT NULL,
            fictive_temp_json TEXT NOT NULL,
            surface_temp REAL,
            center_temp REAL,
            max_stress REAL,
            opd REAL,
            surface_stress REAL,
            center_stress REAL,
            stress_gradient REAL,
            temp_gradient REAL,
            avg_fictive_temp REAL,
            peak_stress REAL,
            relaxation_model TEXT,
            created_at TEXT DEFAULT (datetime('now', 'localtime')),
            FOREIGN KEY (process_id) REFERENCES process_params(id)
        )
    `);

    saveToFile();
    return db;
}

function saveToFile() {
    if (db) {
        const data = db.export();
        const buffer = Buffer.from(data);
        fs.writeFileSync(DB_PATH, buffer);
    }
}

function getDb() {
    return db;
}

function saveProcessParams(params) {
    const stmt = db.prepare(
        'INSERT INTO process_params (name, annealing_temp, cooling_rate, holding_time, glass_thickness) VALUES (?, ?, ?, ?, ?)'
    );
    stmt.bind([params.name, params.annealing_temp, params.cooling_rate, params.holding_time, params.glass_thickness]);
    stmt.step();
    stmt.free();
    var id = getLastInsertRowId();
    saveToFile();
    return id;
}

function getLastInsertRowId() {
    const result = db.exec('SELECT last_insert_rowid() as id');
    return result[0].values[0][0];
}

function getAllProcessParams() {
    const result = db.exec('SELECT * FROM process_params ORDER BY created_at DESC');
    if (result.length === 0) return [];
    const columns = result[0].columns;
    return result[0].values.map(row => {
        const obj = {};
        columns.forEach((col, i) => { obj[col] = row[i]; });
        return obj;
    });
}

function getProcessParamsById(id) {
    const stmt = db.prepare('SELECT * FROM process_params WHERE id = ?');
    stmt.bind([id]);
    if (stmt.step()) {
        const row = stmt.getAsObject();
        stmt.free();
        return row;
    }
    stmt.free();
    return null;
}

function deleteProcessParams(id) {
    db.run('DELETE FROM stress_snapshots WHERE process_id = ?', [id]);
    db.run('DELETE FROM process_params WHERE id = ?', [id]);
    saveToFile();
}

function saveStressSnapshot(snapshot) {
    const stmt = db.prepare(
        'INSERT INTO stress_snapshots (process_id, time_step, temperature_json, stress_json, fictive_temp_json, surface_temp, center_temp, max_stress, opd, surface_stress, center_stress, stress_gradient, temp_gradient, avg_fictive_temp, peak_stress, relaxation_model) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)'
    );
    stmt.bind([
        snapshot.process_id,
        snapshot.time_step,
        snapshot.temperature_json,
        snapshot.stress_json,
        snapshot.fictive_temp_json,
        snapshot.surface_temp,
        snapshot.center_temp,
        snapshot.max_stress,
        snapshot.opd,
        snapshot.surface_stress,
        snapshot.center_stress,
        snapshot.stress_gradient,
        snapshot.temp_gradient,
        snapshot.avg_fictive_temp,
        snapshot.peak_stress || null,
        snapshot.relaxation_model || null
    ]);
    stmt.step();
    stmt.free();
    var id = getLastInsertRowId();
    saveToFile();
    return id;
}

function getStressSnapshots(processId) {
    const stmt = db.prepare('SELECT * FROM stress_snapshots WHERE process_id = ? ORDER BY time_step ASC');
    stmt.bind([processId]);
    const results = [];
    while (stmt.step()) {
        results.push(stmt.getAsObject());
    }
    stmt.free();
    return results;
}

function deleteStressSnapshots(processId) {
    db.run('DELETE FROM stress_snapshots WHERE process_id = ?', [processId]);
    saveToFile();
}

module.exports = {
    initDatabase,
    getDb,
    saveToFile,
    saveProcessParams,
    getAllProcessParams,
    getProcessParamsById,
    deleteProcessParams,
    saveStressSnapshot,
    getStressSnapshots,
    deleteStressSnapshots
};
