const fs = require("fs");
const html = fs.readFileSync("stroop_test.html", "utf8");
const logic = html.split("// ==LOGIC_START==")[1].split("// ==LOGIC_END==")[0];
const L = new Function(logic + "; return { makeTrials, mulberry32, summarize, toCSV };")();
const { makeTrials, mulberry32, summarize, toCSV } = L;
const t = makeTrials(24, mulberry32(1));
const cong = t.filter(x => x.condition === "congruent"), inc = t.filter(x => x.condition === "incongruent");
console.log("trials", t.length, "congruent", cong.length, "incongruent", inc.length);
console.log("congruent all word==ink:", cong.every(x => x.word === x.ink), "| incongruent all word!=ink:", inc.every(x => x.word !== x.ink));
console.log("each word appears equally:", ["RED","GREEN","BLUE","YELLOW"].map(w => t.filter(x => x.word === w).length).join(","));
console.log("trial numbers 1..48 unique:", new Set(t.map(x => x.trial)).size === 48);
// fake data: congruent RT 600, incongruent RT 700, 1 error, 1 timeout
const rows = t.map((x, i) => ({ trial: x.trial, condition: x.condition, word: x.word, ink: x.ink, response: x.ink, correct: 1, rt_ms: x.condition === "congruent" ? 600 : 700 }));
rows[0] = Object.assign({}, rows[0], { response: "TIMEOUT", correct: 0, rt_ms: null });
const s = summarize(rows);
console.log("mean RT congruent/incongruent:", s.congruent.meanRT, s.incongruent.meanRT, "effect", s.stroopEffectMs, "timeouts", s.congruent.timeouts + s.incongruent.timeouts);
const csv = toCSV(rows.slice(0, 3), "P001").split("\n");
console.log(csv[0]); console.log(csv[1]);
