const express = require('express');
const cors = require('cors');
const path = require('path');
const db = require('./db');
const { StressCriteria, AnnealingOptimizer } = require('./optimizer');

const app = express();
const PORT = process.env.PORT || 3001;

app.use(cors());
app.use(express.json({ limit: '10mb' }));
app.use(express.static(path.join(__dirname, 'public')));

app.post('/api/process-params', (req, res) => {
    try {
        const { name, annealing_temp, cooling_rate, holding_time, glass_thickness } = req.body;
        if (!name || annealing_temp == null || cooling_rate == null) {
            return res.status(400).json({ error: 'Missing required fields' });
        }
        const id = db.saveProcessParams({
            name,
            annealing_temp,
            cooling_rate,
            holding_time: holding_time || 300,
            glass_thickness: glass_thickness || 0.01
        });
        res.json({ id, message: 'Process parameters saved' });
    } catch (err) {
        res.status(500).json({ error: err.message });
    }
});

app.get('/api/process-params', (req, res) => {
    try {
        const params = db.getAllProcessParams();
        res.json(params);
    } catch (err) {
        res.status(500).json({ error: err.message });
    }
});

app.get('/api/process-params/:id', (req, res) => {
    try {
        const params = db.getProcessParamsById(req.params.id);
        if (!params) return res.status(404).json({ error: 'Not found' });
        res.json(params);
    } catch (err) {
        res.status(500).json({ error: err.message });
    }
});

app.delete('/api/process-params/:id', (req, res) => {
    try {
        db.deleteProcessParams(req.params.id);
        res.json({ message: 'Deleted' });
    } catch (err) {
        res.status(500).json({ error: err.message });
    }
});

app.post('/api/stress-snapshots', (req, res) => {
    try {
        const snapshot = req.body;
        if (!snapshot.process_id || !snapshot.temperature_json) {
            return res.status(400).json({ error: 'Missing required fields' });
        }
        const id = db.saveStressSnapshot(snapshot);
        res.json({ id, message: 'Stress snapshot saved' });
    } catch (err) {
        res.status(500).json({ error: err.message });
    }
});

app.get('/api/stress-snapshots/:processId', (req, res) => {
    try {
        const snapshots = db.getStressSnapshots(req.params.processId);
        res.json(snapshots);
    } catch (err) {
        res.status(500).json({ error: err.message });
    }
});

app.delete('/api/stress-snapshots/:processId', (req, res) => {
    try {
        db.deleteStressSnapshots(req.params.processId);
        res.json({ message: 'Deleted' });
    } catch (err) {
        res.status(500).json({ error: err.message });
    }
});

app.post('/api/evaluate-stress', (req, res) => {
    try {
        const { result, level, thickness } = req.body;
        if (!result) {
            return res.status(400).json({ error: 'Missing result data' });
        }
        const evaluation = StressCriteria.evaluate(result, level || 'standard', thickness || 0.01);
        res.json(evaluation);
    } catch (err) {
        res.status(500).json({ error: err.message });
    }
});

app.get('/api/stress-criteria', (req, res) => {
    try {
        res.json(StressCriteria.levels);
    } catch (err) {
        res.status(500).json({ error: err.message });
    }
});

app.post('/api/optimize-annealing', (req, res) => {
    try {
        const params = req.body || {};
        const targetLevel = params.targetLevel || 'standard';
        const optimizeType = params.optimizeType || 'simple';

        let result;
        if (optimizeType === 'profile') {
            result = AnnealingOptimizer.optimizeProfile(params, targetLevel);
        } else {
            result = AnnealingOptimizer.optimizeSimple(params, targetLevel);
        }

        res.json(result);
    } catch (err) {
        console.error('Optimization error:', err);
        res.status(500).json({ error: err.message });
    }
});

app.post('/api/suggest-process', (req, res) => {
    try {
        const { thickness, qualityLevel } = req.body;
        if (!thickness) {
            return res.status(400).json({ error: 'Missing thickness parameter' });
        }
        const result = AnnealingOptimizer.suggestProcess(thickness, qualityLevel || 'standard');
        res.json(result);
    } catch (err) {
        console.error('Suggest error:', err);
        res.status(500).json({ error: err.message });
    }
});

app.get('*', (req, res) => {
    res.sendFile(path.join(__dirname, 'public', 'index.html'));
});

async function start() {
    await db.initDatabase();
    app.listen(PORT, () => {
        console.log(`Glass Annealing Simulator server running at http://localhost:${PORT}`);
    });
}

start().catch(err => {
    console.error('Failed to start server:', err);
    process.exit(1);
});
