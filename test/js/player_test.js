// Tests of the movie player's logic (assets/player.html) on fixtures written by
// test/test_ipe_svg.jl: every frame shows exactly the encoded objects in paint
// order, and stepping with the per-frame on/off events reaches the same state.
//
//   node test/js/player_test.js fixture.json
"use strict";
const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const vm = require("node:vm");

const html = fs.readFileSync(path.join(__dirname, "..", "..", "assets", "player.html"), "utf8");
const script = [...html.matchAll(/<script>([\s\S]*?)<\/script>/g)].map((m) => m[1]);
assert.equal(script.length, 1, "expected one inline player script");
const context = { module: { exports: {} } };   // no document: only the logic runs
vm.runInNewContext(script[0], context);
const raw = context.module.exports;
// Arrays made inside the vm context belong to another realm; copy them here.
const BCGMovie = {
  events: (data) => { const e = raw.events(data); return { on: e.on.map((a) => [...a]), off: e.off.map((a) => [...a]) }; },
  frame: (data, f) => [...raw.frame(data, f)],
};

function objectsOf(data, indices) {
  return indices.map((i) => data.objects[data.placements[i][0] - 1]);
}

// Step from frame 1 to the last frame as the player does when playing.
function checkStepping(data) {
  const n = data.durations.length;
  const ev = BCGMovie.events(data);
  const live = new Set();
  data.placements.forEach((p, i) => { if (p[1] === 0) live.add(i); });
  for (let f = 1; f <= n; f++) {
    ev.off[f].forEach((i) => live.delete(i));
    ev.on[f].forEach((i) => live.add(i));
    const got = [...live].sort((a, b) => a - b);
    assert.deepEqual(got, BCGMovie.frame(data, f), `stepping to frame ${f}`);
  }
}

const fixtures = JSON.parse(fs.readFileSync(process.argv[2], "utf8"));
let checks = 0;
fixtures.forEach((fx, k) => {
  const data = fx.movie;
  assert.equal(data.durations.length, fx.frames.length, `movie ${k}: frame count`);
  fx.frames.forEach((expected, f) => {
    assert.deepEqual(objectsOf(data, BCGMovie.frame(data, f + 1)), expected, `movie ${k}, frame ${f + 1}`);
    checks++;
  });
  checkStepping(data);
  checks++;
});
console.log(`player logic ok: ${fixtures.length} movies, ${checks} checks`);
