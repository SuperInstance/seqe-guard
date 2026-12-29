import assert from "node:assert/strict";
import test from "node:test";
import {
  SeqEGuard,
  bonferroniRejections,
  holmRejections,
  kappaCalibrator,
  logCalibrator,
  thresholdCalibrator,
  guardedE,
  guardedLogE,
} from "../src/index.ts";

test("paper example 2: weak signals", () => {
  const g = new SeqEGuard(0.05);
  for (let i = 0; i < 300; i++) g.observeE(0.9, false);
  for (let i = 0; i < 700; i++) g.observeE(1.1, true);
  assert.equal(g.bound, 337); // paper states >= 306
  assert.ok(Math.abs((g.fdpUpperBound() as number) - (1 - 337 / 700)) < 1e-12);
});

test("single e-value and unqueried drag", () => {
  const g = new SeqEGuard(0.05);
  assert.equal(g.observeE(20, true), 1);
  const h = new SeqEGuard(0.05);
  h.observeE(0.01, false);
  assert.equal(h.observeE(10, true), 0);
  assert.equal(h.observeE(10, true), 0);
});

test("calibrators", () => {
  const k = kappaCalibrator(0.5);
  assert.ok(Math.abs(Math.exp(k(0.01)) - 5) < 1e-12);
  assert.equal(k(0), Infinity);
  assert.ok(Math.abs(Math.exp(logCalibrator(Math.exp(-1))) - 1) < 1e-12);
  assert.ok(Math.abs(Math.exp(thresholdCalibrator(0.05)(0.05)) - 20) < 1e-9);
  assert.throws(() => kappaCalibrator(1));
  assert.throws(() => k(1.1));
});

test("post-hoc subset queries and errors", () => {
  const g = new SeqEGuard(0.05);
  [0.5, 30, 0.9, 25, 1.2, 40, 0.1].forEach((e, i) =>
    g.observeE(e, i % 2 === 1),
  );
  assert.equal(g.trueDiscoveryLowerBound([1, 3, 5]), g.bound);
  assert.equal(g.trueDiscoveryLowerBound([1]), 0);
  assert.equal(g.trueDiscoveryLowerBound([1, 3]), 1);
  assert.throws(() => g.trueDiscoveryLowerBound([7]));
  assert.throws(() => g.trueDiscoveryLowerBound([1, 1]));
});

test("zero e-value freezes but keeps bound", () => {
  const g = new SeqEGuard(0.05);
  assert.equal(g.observeE(100, true), 1);
  assert.equal(g.observeE(0, true), 1);
  assert.equal(g.observeLogE(1000, true), 1);
});

test("bonferroni and holm", () => {
  const ps = [0.009, 0.011, 0.5, 0.6, 0.7];
  assert.equal(bonferroniRejections(ps, 0.05), 1);
  assert.equal(holmRejections(ps, 0.05), 2);
});

test("bet cap: zero freezes unguarded, guarded survives", () => {
  const g0 = new SeqEGuard(0.05);
  assert.equal(g0.observeE(100, true), 1);
  assert.equal(g0.observeE(0, true), 1);
  assert.equal(g0.observeE(1000, true), 1);
  assert.equal(g0.observeE(1000, true), 1);
  const g = new SeqEGuard(0.05);
  assert.equal(guardedE(0, 0.01), 0.01);
  assert.equal(guardedLogE(-Infinity, 0.01), Math.log(0.01));
  assert.throws(() => guardedE(1, 0));
  assert.throws(() => guardedE(1, 1));
  assert.equal(g.observeEGuarded(100, 0.01, true), 1);
  assert.equal(g.observeEGuarded(0, 0.01, true), 1);
  assert.equal(g.observeEGuarded(1000, 0.01, true), 1);
  assert.equal(g.observeEGuarded(1000, 0.01, true), 2);
});

test("bet cap: full precision for tiny eps (same cases as Rust)", () => {
  const cases: [number, number, number][] = [
    [1e-15, -1e-3, -0.000999999999999999],
    [1e-12, 5.0, 4.999999999999007],
  ];
  for (const [eps, logE, want] of cases) {
    const got = guardedLogE(logE, eps);
    assert.ok(Math.abs(got - want) <= 1e-15 * Math.abs(want), `eps=${eps}: ${got}`);
  }
});
