const L = 3.569, W = 1.778, R = 0.026250, A = 0.10;
const E_BALL = 0.95, E_CUSH = 0.90, RHO = 0.055, V_MIN = 1e-4;
const POCKETS = [[0,0],[L,0],[0,W],[L,W],[L/2,0],[L/2,W]];
const POCKET_NAMES = ["bottom-left","bottom-right","top-left","top-right","middle-bottom","middle-top"];
const TOL = 1e-10, EPS_SEP = 1e-9, FOUR_R2 = (2*R)*(2*R), RHO2 = RHO*RHO;

function cubicRealRoots(a,b,c,d){
  if (Math.abs(a) < 1e-300){
    if (Math.abs(b) < 1e-300){
      if (Math.abs(c) < 1e-300) return [];
      return [-d/c];
    }
    const disc = c*c - 4*b*d;
    if (disc < 0) return [];
    const s = Math.sqrt(disc);
    return [(-c+s)/(2*b), (-c-s)/(2*b)];
  }
  b /= a; c /= a; d /= a;
  const p = c - b*b/3, q = 2*b*b*b/27 - b*c/3 + d, off = -b/3;
  const disc = (q/2)*(q/2) + (p/3)*(p/3)*(p/3);
  const cbrt = (x) => Math.sign(x) * Math.pow(Math.abs(x), 1/3);
  if (disc > 0){
    const s = Math.sqrt(disc);
    return [cbrt(-q/2 + s) + cbrt(-q/2 - s) + off];
  }
  if (Math.abs(p) < 1e-300) return [off];
  const m = 2*Math.sqrt(-p/3);
  let arg = 3*q/(p*m); arg = Math.max(-1, Math.min(1, arg));
  const th = Math.acos(arg)/3;
  return [m*Math.cos(th)+off, m*Math.cos(th-2*Math.PI/3)+off, m*Math.cos(th+2*Math.PI/3)+off];
}

function firstRootQuartic(c4,c3,c2,c1,c0,tmax){
  const f = (t) => (((c4*t + c3)*t + c2)*t + c1)*t + c0;
  const crits = cubicRealRoots(4*c4, 3*c3, 2*c2, c1).filter(t => t > TOL && t < tmax).sort((x,y)=>x-y);
  const knots = [TOL, ...crits, tmax];
  let fa = f(knots[0]);
  for (let i = 0; i < knots.length-1; i++){
    const a_ = knots[i], b_ = knots[i+1], fb = f(b_);
    if (fa > 0 && fb <= 0){
      let lo = a_, hi = b_;
      for (let k = 0; k < 80; k++){
        const mid = 0.5*(lo+hi);
        if (f(mid) > 0) lo = mid; else hi = mid;
        if (hi - lo < 1e-14) break;
      }
      return hi;
    }
    fa = fb;
  }
  return null;
}

class Ball{
  constructor(x,y,name){ this.x=x; this.y=y; this.vx=0; this.vy=0; this.s=0; this.active=true; this.name=name; }
  setVel(vx,vy){ this.vx=vx; this.vy=vy; this.s=Math.hypot(vx,vy); }
}

class Simulator{
  constructor(balls){ this.balls=balls; this.t=0; this.pocketed=[]; this.cushions=0; this.collisions=0; }
  advance(dt){
    for (const b of this.balls){
      const s = b.s;
      if (!b.active || s < V_MIN) continue;
      const tau = dt < s/A ? dt : s/A;
      const ux = b.vx/s, uy = b.vy/s;
      b.x += b.vx*tau - 0.5*A*tau*tau*ux;
      b.y += b.vy*tau - 0.5*A*tau*tau*uy;
      const ns = s - A*tau;
      if (ns < V_MIN) b.setVel(0,0); else b.setVel(ux*ns, uy*ns);
    }
    this.t += dt;
  }
  nextEvent(){
    const moving = this.balls.filter(b => b.active && b.s >= V_MIN);
    if (!moving.length) return null;
    let bestT = Math.min(...moving.map(b => b.s/A));
    let bestKind = "stop", bestPay = null;
    const act = this.balls.filter(b => b.active);
    for (let i = 0; i < act.length; i++){
      const bi = act[i], si = bi.s, mi = si >= V_MIN;
      for (let j = i+1; j < act.length; j++){
        const bj = act[j], sj = bj.s;
        if (!mi && sj < V_MIN) continue;
        let tmax = bestT;
        if (mi && si/A < tmax) tmax = si/A;
        if (sj >= V_MIN && sj/A < tmax) tmax = sj/A;
        if (tmax <= TOL) continue;
        const dpx = bi.x-bj.x, dpy = bi.y-bj.y;
        if (Math.hypot(dpx,dpy) - 2*R > (si+sj)*tmax) continue;
        const dvx = bi.vx-bj.vx, dvy = bi.vy-bj.vy;
        let qix=0,qiy=0,qjx=0,qjy=0;
        if (mi){ qix = -0.5*A*bi.vx/si; qiy = -0.5*A*bi.vy/si; }
        if (sj >= V_MIN){ qjx = -0.5*A*bj.vx/sj; qjy = -0.5*A*bj.vy/sj; }
        const dqx = qix-qjx, dqy = qiy-qjy;
        const c4 = dqx*dqx + dqy*dqy;
        const c3 = 2*(dvx*dqx + dvy*dqy);
        const c2 = dvx*dvx + dvy*dvy + 2*(dpx*dqx + dpy*dqy);
        const c1 = 2*(dpx*dvx + dpy*dvy);
        const c0 = dpx*dpx + dpy*dpy - FOUR_R2;
        if (c0 <= 0) continue;
        const t = firstRootQuartic(c4,c3,c2,c1,c0,tmax);
        if (t === null) continue;
        const rpx = dpx + dvx*t + dqx*t*t, rpy = dpy + dvy*t + dqy*t*t;
        const rvx = dvx + 2*dqx*t,          rvy = dvy + 2*dqy*t;
        if (rpx*rvx + rpy*rvy >= -1e-12) continue;
        bestT = t; bestKind = "bb"; bestPay = [bi,bj];
      }
    }
    for (const b of moving){
      const s = b.s;
      let tmax = Math.min(bestT, s/A);
      if (tmax <= TOL) continue;
      const ux = b.vx/s, uy = b.vy/s, qx = -0.5*A*ux, qy = -0.5*A*uy;
      const axes = [[b.x,b.vx,qx,R,L-R],[b.y,b.vy,qy,R,W-R]];
      for (const [p0,v0,q0,lo,hi] of axes){
        for (const wall of [lo,hi]){
          const cc = p0-wall, bb_ = v0, aa = q0;
          let roots = [];
          if (Math.abs(aa) < 1e-300){ if (Math.abs(bb_) > 1e-300) roots = [-cc/bb_]; }
          else {
            const disc = bb_*bb_ - 4*aa*cc;
            if (disc >= 0){ const sq = Math.sqrt(disc); roots = [(-bb_+sq)/(2*aa), (-bb_-sq)/(2*aa)]; }
          }
          for (const t of roots){
            if (t > TOL && t <= tmax){
              const vax = v0 + 2*q0*t;
              if ((wall === hi && vax > 0) || (wall === lo && vax < 0)){
                if (t < bestT){ bestT = t; bestKind = "cushion"; bestPay = b; }
                tmax = t;
              }
            }
          }
        }
      }
      for (let k = 0; k < 6; k++){
        const [cx,cy] = POCKETS[k];
        const dpx = b.x-cx, dpy = b.y-cy;
        if (Math.hypot(dpx,dpy) - RHO > s*tmax) continue;
        const c4 = qx*qx + qy*qy;
        const c3 = 2*(b.vx*qx + b.vy*qy);
        const c2 = b.vx*b.vx + b.vy*b.vy + 2*(dpx*qx + dpy*qy);
        const c1 = 2*(dpx*b.vx + dpy*b.vy);
        const c0 = dpx*dpx + dpy*dpy - RHO2;
        if (c0 <= 0) return [TOL, "pocket", [b,k]];
        const t = firstRootQuartic(c4,c3,c2,c1,c0, Math.min(tmax,bestT));
        if (t !== null && t < bestT){ bestT = t; bestKind = "pocket"; bestPay = [b,k]; }
      }
    }
    return [bestT, bestKind, bestPay];
  }
  step(){
    const ev = this.nextEvent();
    if (!ev) return false;
    const [dt, kind, pay] = ev;
    this.advance(dt);
    if (kind === "stop"){
      for (const b of this.balls) if (b.active && b.s < 2*V_MIN) b.setVel(0,0);
    } else if (kind === "bb"){
      const [bi,bj] = pay;
      let nx = bj.x-bi.x, ny = bj.y-bi.y;
      const dd = Math.hypot(nx,ny); nx /= dd; ny /= dd;
      const vin = bi.vx*nx + bi.vy*ny, vjn = bj.vx*nx + bj.vy*ny;
      const vin2 = 0.5*(1-E_BALL)*vin + 0.5*(1+E_BALL)*vjn;
      const vjn2 = 0.5*(1+E_BALL)*vin + 0.5*(1-E_BALL)*vjn;
      bi.setVel(bi.vx + (vin2-vin)*nx, bi.vy + (vin2-vin)*ny);
      bj.setVel(bj.vx + (vjn2-vjn)*nx, bj.vy + (vjn2-vjn)*ny);
      bi.x -= EPS_SEP*nx; bi.y -= EPS_SEP*ny;
      bj.x += EPS_SEP*nx; bj.y += EPS_SEP*ny;
      this.collisions++;
    } else if (kind === "cushion"){
      const b = pay;
      if (b.x <= R + 1e-7 && b.vx < 0){ b.setVel(-E_CUSH*b.vx, b.vy); b.x = R + EPS_SEP; }
      else if (b.x >= L - R - 1e-7 && b.vx > 0){ b.setVel(-E_CUSH*b.vx, b.vy); b.x = L - R - EPS_SEP; }
      if (b.y <= R + 1e-7 && b.vy < 0){ b.setVel(b.vx, -E_CUSH*b.vy); b.y = R + EPS_SEP; }
      else if (b.y >= W - R - 1e-7 && b.vy > 0){ b.setVel(b.vx, -E_CUSH*b.vy); b.y = W - R - EPS_SEP; }
      this.cushions++;
    } else if (kind === "pocket"){
      const [b,k] = pay;
      b.active = false; b.setVel(0,0);
      this.pocketed.push({t:this.t, name:b.name, pocket:POCKET_NAMES[k]});
    }
    return true;
  }
}

/* ---------- the exact shot from the paper (construction/cluster_21.json) ---------- */
const EXACT = {
  cue: [0.4213893881275674, 0.9243833802367615],
  v0: 12.0,
  phi: -0.06502241672596037,
  balls: [
    [0.8679263100239593,0.9325092032174271],[0.8150967972178801,0.8460155345252701],
    [0.7946760828304831,0.6883009752215599],[0.8383539937910323,0.6572520430143751],
    [0.5381339872261338,0.3309172048029321],[0.9769333254606345,0.9003825169997317],
    [1.0295214381280933,0.9113556966043629],[0.9262926935713223,1.402489613193951],
    [0.9752043524924635,1.4242969145141138],[0.9255122722154077,0.8112703731566383],
    [1.4718007058362834,0.6377632311494803],[1.4556245196293254,0.7389811992646131],
    [1.4935758750008747,1.074316232314972],[1.5401999548797398,0.6343518030779671],
    [1.5849000737269472,0.6045555006294021],[1.5885361979360417,0.7572012932256591],
    [1.6644531014206276,0.6416582468010263],[1.6664184647250844,0.7458927147770114],
    [1.7270432532684032,0.6337001073760743],[1.7770555206320002,0.7344502159425722],
    [1.1655791669792832,0.9565356228199543]
  ]
};
const NAMES = ["cue", ...Array.from({length:21}, (_,i)=>"b"+(i+1))];

/* ---------- run the shot and keep a snapshot at every event ---------- */
function runShot({v0, dphi, dx, dy, layout}){
  const src = layout || {cue: EXACT.cue, balls: EXACT.balls};
  const balls = [new Ball(src.cue[0]+dx, src.cue[1]+dy, "cue")];
  src.balls.forEach(([x,y],i) => balls.push(new Ball(x,y,"b"+(i+1))));
  const phi = EXACT.phi + dphi;
  balls[0].setVel(v0*Math.cos(phi), v0*Math.sin(phi));
  const sim = new Simulator(balls);
  const snaps = [[0, balls.map(b=>[b.x,b.y,b.vx,b.vy,b.active])]];
  let n = 0;
  while (n < 6000 && sim.t < 60){
    if (!sim.balls.some(b => b.active && b.s >= V_MIN)) break;
    if (!sim.step()) break;
    snaps.push([sim.t, sim.balls.map(b=>[b.x,b.y,b.vx,b.vy,b.active])]);
    n++;
  }
  return {sim, snaps, events:n, tEnd:sim.t};
}

function stateAt(snaps, t){
  let k = 0;
  for (let i = 0; i < snaps.length; i++){ if (snaps[i][0] <= t + 1e-12) k = i; else break; }
  const [ts, st] = snaps[k], dt = t - ts;
  return st.map(([x,y,vx,vy,act]) => {
    const s = Math.hypot(vx,vy);
    if (act && s >= V_MIN && dt > 0){
      const tau = Math.min(dt, s/A), ux = vx/s, uy = vy/s;
      x += vx*tau - 0.5*A*tau*tau*ux;
      y += vy*tau - 0.5*A*tau*tau*uy;
    }
    return [x,y,act];
  });
}


export { L, W, R, A, V_MIN, POCKETS, POCKET_NAMES, Ball, Simulator, EXACT, NAMES, runShot, stateAt };
