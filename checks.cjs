'use strict';
// Node.js, standard library only. No files or network access are required.
// The simulations below are finite diagnostics. No proof uses them.
const assert = require('node:assert/strict');

const seed = 0x24681231;
let state = seed;
function uniform() {
    state = (Math.imul(1664525, state) + 1013904223) >>> 0;
    return (state + 0.5) / 4294967296;
}

// For n uniform spacings the length vector has Dirichlet(1,...,1) law.
// Numerical cancellation in P(L1,L2 > x/n) - P(L1 > x/n)^2 is
// avoided by taking logarithms of the ratio of the two probabilities.
function finiteVariance(n, x) {
    assert(2*x < n);
    const p = Math.exp((n-1)*Math.log1p(-x/n));
    const off = p*p*Math.expm1((n-1)*Math.log1p(-((x/(n-x))**2)));
    return p*(1-p) + (n-1)*off;
}

// RK4 for the max-2 equations F'=x*f and (log f)'=-2*F.
// Run first with f(0)=1, then normalize the limiting mass of F to 1.
function max2Profile(dt) {
    const end = 16;
    let f = 1, F = 0, L = 0;
    function field(t, a, b) { return [t*b, -2*a]; }
    for (let j=0; j<Math.round(end/dt); j++) {
        const x = dt*j;
        const [a1,b1] = field(x,F,f);
        const [a2,b2] = field(x+0.5*dt,F+0.5*dt*a1,Math.exp(L+0.5*dt*b1));
        const [a3,b3] = field(x+0.5*dt,F+0.5*dt*a2,Math.exp(L+0.5*dt*b2));
        const [a4,b4] = field(x+dt,F+dt*a3,Math.exp(L+dt*b3));
        F += dt/6*(a1+2*a2+2*a3+a4);
        L += dt/6*(b1+2*b2+2*b3+b4);
        f = Math.exp(L);
    }
    const alpha = 1/F;
    return { f0: alpha*alpha/F, A: Math.exp(L+2*end/alpha)*alpha*alpha/F };
}

// A complete binary tree stores lengths in its leaves and total lengths
// in its internal nodes. Descending by mass samples a length-biased leaf.
// Labels k=1,2,-2 denote uniform, max-2 and min-2, respectively.
function simulate(n, k, rep) {
    assert((n & (n-1)) === 0 && [1,2,-2].includes(k));
    const tree = new Float64Array(2*n);
    const values = [];
    let a=0, b=0, c=0, d=0, e=0;
    function set(i, v) {
        i += n;
        tree[i] = v;
        while (i>1) {
            i >>= 1;
            tree[i] = tree[2*i] + tree[2*i+1];
        }
    }
    function pick() {
        let p=1, u=uniform();
        while (p<n) {
            p *= 2;
            if (u>=tree[p]) { u-=tree[p]; p++; }
        }
        return p-n;
    }
    for (let r=0; r<rep; r++) {
        tree.fill(0);
        set(0,1);
        for (let i=1; i<n; i++) {
            let j=pick();
            if (k!==1) {
                const h=pick();
                if ((tree[h+n]-tree[j+n])*k>0) j=h;
            }
            const size=tree[n+j], t=uniform()*size;
            set(i,t);
            set(j,size-t);
        }
        assert(Math.abs(tree[1]-1)<1e-12);
        let max=0, N=0;
        for (let i=n; i<2*n; i++) {
            max=Math.max(tree[i],max);
            if (tree[i]*n<=1) N++;
        }
        const y=k>0 ? k*n*max-Math.log(n) : Math.sqrt(n)*max;
        const g=N/Math.sqrt(n);
        a+=g; b+=g*g; c+=y; d+=y*y; e+=y*g;
        values.push(y);
    }
    values.sort((u,v)=>u-v);
    const gVar=(b-a*a/rep)/rep, yVar=(d-c*c/rep)/rep;
    return {n,k,rep,gVar,scaledExtremeMean:c/rep,scaledExtremeSd:Math.sqrt(yVar),
            corrExtremeCdf:(e-a*c/rep)/(rep*Math.sqrt(gVar*yVar)),
            q:[.10,.5,.90].map(u=>values[Math.floor(rep*u)])};
}

// For a fixed rank b, each threshold z freezes when D(z) first reaches b.
// Subsequent splits must stay below z. Compare the actual list of longer
// intervals at every subsequent step to the list at the crossing time.
function fixedRank(b) {
    const lengths = [1];
    const levels = [3,4,5,6,7,8,9].map(i=>({z:2**(-i)}));
    for (let n=1; n<=1024; n++) {
        lengths.sort((x,y)=>x-y);
        let mass=0, pick;
        for (let i=0; i<n; i++) {
            mass+=lengths[i];
            if (mass>=b && pick===undefined) pick=i;
        }
        assert(Math.abs(mass-1)<1e-12);
        for (const level of levels) {
            const z=level.z;
            if (level.frozen) {
                assert.deepEqual(lengths.filter(l=>l>z),level.frozen);
                continue;
            }
            const D=lengths.reduce((s,l)=>s+(l<=z ? l : 0),0);
            if (D>=b) {
                assert(D<=b+2*z+1e-12);
                Object.assign(level,{n,D,frozen:lengths.filter(l=>l>z)});
            }
        }
        if (n===1024) break;
        const u=uniform()*lengths[pick];
        lengths.push(lengths[pick]-u);
        lengths[pick]=u;
    }
    return levels.map(({z,n,D,frozen})=>{
        assert(frozen);
        const frozenMass=frozen.reduce((s,l)=>s+l,0);
        assert(Math.abs(frozenMass+D-1)<1e-12);
        return {z,n,D,frozenMass};
    });
}

const out = {
    seed,
    k1ExpectedVariance:Math.exp(-1)-2*Math.exp(-2),
    k1ExpectedExtreme:.5772156649,
    k2ExpectedConstants:max2Profile(.001),
    k2ExpectedFine:max2Profile(.0005),
    sim:[]
};
assert(Math.abs(out.k2ExpectedFine.A-out.k2ExpectedConstants.A)<1e-8);
out.k2ExpectedExtreme=Math.log(out.k2ExpectedFine.A/2)+.5772156649;
for (const k of [1,2,-2]) {
    for (const n of [512,4096]) out.sim.push(simulate(n,k,1024));
}
out.uniformVariances=[.25,1,2,5].map(x=>{
    const limit=Math.exp(-x)-(1+x*x)*Math.exp(-2*x);
    const finite=[512,4096,1e6].map(n=>({n,variance:finiteVariance(n,x)}));
    assert(Math.abs(finite[2].variance-limit)<1e-6);
    return {x,limit,finite};
});
out.fixedRank={b:.375,thresholds:fixedRank(.375)};
console.log(JSON.stringify(out,null,2));
