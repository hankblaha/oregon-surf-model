"""Check model.js against model.py on random scenarios."""
import json, random, subprocess, model
spots = model.load()
random.seed(1)
cases = []
for _ in range(60):
    n = random.choice([1, 1, 2, 3])
    sw = [(round(random.uniform(1, 25), 1), random.choice([7, 9, 11, 13, 15, 17, 19]), random.randint(170, 350)) for _ in range(n)]
    wind = (random.randint(0, 359), random.choice([0, 3, 8, 15, 25]))
    cases.append((sw, wind))
py = [[model.score_spot(s, sw, wind)["score"] for s in spots] for sw, wind in cases]
js = json.loads(subprocess.check_output(["node", "-e", """
const SM=require('./model.js'),fs=require('fs');
const G=JSON.parse(fs.readFileSync('data/geometry.json')),C=JSON.parse(process.argv[1]);
if(fs.existsSync('data/refraction.json'))SM.setRefraction(JSON.parse(fs.readFileSync('data/refraction.json')));
console.log(JSON.stringify(C.map(([sw,w])=>G.map(s=>+SM.scoreSpot(s,sw,w).score.toFixed(3)))));
""", json.dumps(cases)]))
bad = max(abs(a - b) for r1, r2 in zip(py, js) for a, b in zip(r1, r2))
print("cases", len(cases) * len(spots), "max diff", bad)
