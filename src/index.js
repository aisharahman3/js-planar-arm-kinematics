// Kinematics for planar revolute arms lying in the XY plane.
//
// Two paths are provided:
//   * forwardKinematics / analyticIK2R  -- the closed form for a 2-link arm,
//     which is exact and fast.
//   * forwardChain / jacobianIK         -- a general n-link forward map plus a
//     damped-least-squares numerical IK that works for any number of links.
//
// Joint angles are radians, measured relative to the previous link.

const EPS = 1e-12;

/**
 * Forward kinematics of a 2R arm.
 * @param {number} l1 length of link 1
 * @param {number} l2 length of link 2
 * @param {number} t1 shoulder angle
 * @param {number} t2 elbow angle (relative to link 1)
 * @returns {{x:number,y:number}} end-effector position
 */
export function forwardKinematics(l1, l2, t1, t2) {
  const x = l1 * Math.cos(t1) + l2 * Math.cos(t1 + t2);
  const y = l1 * Math.sin(t1) + l2 * Math.sin(t1 + t2);
  return { x, y };
}

/**
 * Analytic inverse kinematics for a 2R arm.
 *
 * Returns both the "elbow-up" and "elbow-down" solutions when the target is
 * reachable, or null when it lies outside the annulus [|l1-l2|, l1+l2].
 *
 * @returns {null | { elbowUp: {t1:number,t2:number}, elbowDown: {t1:number,t2:number} }}
 */
export function analyticIK2R(l1, l2, x, y) {
  const r2 = x * x + y * y;
  const r = Math.sqrt(r2);

  // Reachability check (with a small tolerance on the boundary).
  const reachMax = l1 + l2;
  const reachMin = Math.abs(l1 - l2);
  if (r > reachMax + 1e-9 || r < reachMin - 1e-9) return null;

  // cos(t2) from the law of cosines; clamp to guard against round-off.
  let c2 = (r2 - l1 * l1 - l2 * l2) / (2 * l1 * l2);
  c2 = Math.min(1, Math.max(-1, c2));
  const s2 = Math.sqrt(Math.max(0, 1 - c2 * c2));

  const solve = (sign) => {
    const t2 = Math.atan2(sign * s2, c2);
    // t1 = atan2(y,x) - atan2(l2 sin t2, l1 + l2 cos t2)
    const k1 = l1 + l2 * Math.cos(t2);
    const k2 = l2 * Math.sin(t2);
    const t1 = Math.atan2(y, x) - Math.atan2(k2, k1);
    return { t1, t2 };
  };

  return { elbowUp: solve(-1), elbowDown: solve(+1) };
}

/**
 * Forward map of a general planar chain of revolute joints.
 * @param {number[]} lengths link lengths, one per joint
 * @param {number[]} angles joint angles, same length as `lengths`
 * @returns {{x:number,y:number,phi:number}} tip position and total orientation
 */
export function forwardChain(lengths, angles) {
  if (lengths.length !== angles.length) {
    throw new Error("lengths and angles must have equal length");
  }
  let x = 0;
  let y = 0;
  let acc = 0; // cumulative angle
  for (let i = 0; i < lengths.length; i++) {
    acc += angles[i];
    x += lengths[i] * Math.cos(acc);
    y += lengths[i] * Math.sin(acc);
  }
  return { x, y, phi: acc };
}

/**
 * Position Jacobian (2 x n) of a planar chain, evaluated at `angles`.
 * Column i is d(tip)/d(theta_i).
 */
export function positionJacobian(lengths, angles) {
  const n = lengths.length;
  // Precompute the cumulative joint positions.
  const cumAngle = new Array(n);
  let acc = 0;
  for (let i = 0; i < n; i++) {
    acc += angles[i];
    cumAngle[i] = acc;
  }
  // Tip position.
  const { x: tx, y: ty } = forwardChain(lengths, angles);

  // Position of the base of link i (joint i axis location).
  const jacX = new Array(n);
  const jacY = new Array(n);
  let px = 0;
  let py = 0;
  for (let i = 0; i < n; i++) {
    // Joint i rotates everything from link i onward about (px, py).
    jacX[i] = -(ty - py);
    jacY[i] = tx - px;
    px += lengths[i] * Math.cos(cumAngle[i]);
    py += lengths[i] * Math.sin(cumAngle[i]);
  }
  return { jacX, jacY };
}

/**
 * Damped least squares (Levenberg-Marquardt) inverse kinematics for a general
 * planar chain. Iterates joint angles until the tip reaches (targetX, targetY)
 * or the iteration budget is exhausted.
 *
 * @param {number[]} lengths
 * @param {number[]} seed initial joint angles (also the starting guess)
 * @param {number} targetX
 * @param {number} targetY
 * @param {object} [opt]
 * @param {number} [opt.lambda=0.05] damping factor
 * @param {number} [opt.tol=1e-8] positional tolerance
 * @param {number} [opt.maxIter=500]
 * @returns {{ angles:number[], error:number, iterations:number, converged:boolean }}
 */
export function jacobianIK(lengths, seed, targetX, targetY, opt = {}) {
  const lambda = opt.lambda ?? 0.05;
  const tol = opt.tol ?? 1e-8;
  const maxIter = opt.maxIter ?? 500;

  const angles = seed.slice();
  let iterations = 0;
  let error = Infinity;

  for (; iterations < maxIter; iterations++) {
    const { x, y } = forwardChain(lengths, angles);
    const ex = targetX - x;
    const ey = targetY - y;
    error = Math.hypot(ex, ey);
    if (error < tol) break;

    const { jacX, jacY } = positionJacobian(lengths, angles);

    // Damped least squares: dtheta = J^T (J J^T + lambda^2 I)^-1 e
    // For a 2xN Jacobian, J J^T is just a 2x2 matrix -- invert it directly.
    let a = 0, b = 0, c = 0; // symmetric 2x2: [[a,b],[b,c]]
    for (let i = 0; i < lengths.length; i++) {
      a += jacX[i] * jacX[i];
      b += jacX[i] * jacY[i];
      c += jacY[i] * jacY[i];
    }
    a += lambda * lambda;
    c += lambda * lambda;

    const det = a * c - b * b;
    if (Math.abs(det) < EPS) break; // singular; bail out gracefully

    // (J J^T + l^2 I)^-1 * e
    const ia = c / det;
    const ib = -b / det;
    const ic = a / det;
    const wx = ia * ex + ib * ey;
    const wy = ib * ex + ic * ey;

    // dtheta_i = J^T * w
    for (let i = 0; i < lengths.length; i++) {
      angles[i] += jacX[i] * wx + jacY[i] * wy;
    }
  }

  return { angles, error, iterations, converged: error < tol };
}
