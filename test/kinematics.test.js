import { test } from "node:test";
import assert from "node:assert/strict";

import {
  forwardKinematics,
  analyticIK2R,
  forwardChain,
  jacobianIK,
} from "../src/index.js";

const near = (a, b, eps = 1e-9) => Math.abs(a - b) < eps;

test("2R forward kinematics, straight arm", () => {
  // Both links aligned along +x: tip at (l1 + l2, 0).
  const { x, y } = forwardKinematics(2, 1, 0, 0);
  assert.ok(near(x, 3));
  assert.ok(near(y, 0));
});

test("2R forward kinematics, right-angle elbow", () => {
  // Shoulder 0, elbow +90deg: link1 along +x, link2 along +y.
  const { x, y } = forwardKinematics(2, 1, 0, Math.PI / 2);
  assert.ok(near(x, 2));
  assert.ok(near(y, 1));
});

test("analytic IK inverts forward kinematics", () => {
  const l1 = 2, l2 = 1.5;
  const t1 = 0.6, t2 = -0.9;
  const target = forwardKinematics(l1, l2, t1, t2);
  const sol = analyticIK2R(l1, l2, target.x, target.y);
  assert.ok(sol !== null);

  // At least one of the two solutions must reproduce the target.
  const back1 = forwardKinematics(l1, l2, sol.elbowUp.t1, sol.elbowUp.t2);
  const back2 = forwardKinematics(l1, l2, sol.elbowDown.t1, sol.elbowDown.t2);
  const ok1 = near(back1.x, target.x, 1e-7) && near(back1.y, target.y, 1e-7);
  const ok2 = near(back2.x, target.x, 1e-7) && near(back2.y, target.y, 1e-7);
  assert.ok(ok1 && ok2, "both branches should hit the target");
});

test("unreachable target returns null", () => {
  // |target| = 10, but max reach is 3.
  assert.equal(analyticIK2R(2, 1, 10, 0), null);
});

test("forwardChain matches the 2R closed form", () => {
  const lengths = [2, 1];
  const angles = [0.3, 0.4];
  const chain = forwardChain(lengths, angles);
  const closed = forwardKinematics(2, 1, 0.3, 0.4);
  assert.ok(near(chain.x, closed.x));
  assert.ok(near(chain.y, closed.y));
});

test("jacobianIK reaches a target for a 3-link arm", () => {
  const lengths = [1, 1, 1];
  const seed = [0.1, 0.1, 0.1];
  const target = { x: 1.5, y: 1.0 };
  const res = jacobianIK(lengths, seed, target.x, target.y, { maxIter: 2000 });
  assert.ok(res.converged, `error ${res.error}`);

  const tip = forwardChain(lengths, res.angles);
  assert.ok(near(tip.x, target.x, 1e-6));
  assert.ok(near(tip.y, target.y, 1e-6));
});

test("jacobianIK stays put when already on target", () => {
  const lengths = [2, 1];
  const seed = [0, 0]; // tip at (3, 0)
  const res = jacobianIK(lengths, seed, 3, 0);
  assert.ok(res.converged);
  assert.equal(res.iterations, 0);
});
