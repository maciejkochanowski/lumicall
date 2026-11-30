// Statistics used by the method explorer of the lumicall guide.
const LS = (() => {
  function erfc(x) { // Numerical Recipes erfcc, relative error < 1.2e-7
    const z = Math.abs(x), t = 1 / (1 + 0.5 * z);
    const r = t * Math.exp(-z * z - 1.26551223 + t * (1.00002368 + t * (0.37409196 + t * (0.09678418 + t * (-0.18628806 +
      t * (0.27886807 + t * (-1.13520398 + t * (1.48851587 + t * (-0.82215223 + t * 0.17087277)))))))));
    return x >= 0 ? r : 2 - r;
  }
  const normSf = z => 0.5 * erfc(z / Math.SQRT2);
  function lnGamma(x) {
    const c = [76.18009172947146, -86.50532032941677, 24.01409824083091, -1.231739572450155, 0.1208650973866179e-2, -0.5395239384953e-5];
    let y = x, tmp = x + 5.5; tmp -= (x + 0.5) * Math.log(tmp); let ser = 1.000000000190015;
    for (const cj of c) ser += cj / ++y;
    return -tmp + Math.log(2.5066282746310005 * ser / x);
  }
  function betacf(a, b, x) {
    let qab = a + b, qap = a + 1, qam = a - 1, c = 1, d = 1 - qab * x / qap;
    if (Math.abs(d) < 1e-300) d = 1e-300; d = 1 / d; let h = d;
    for (let m = 1; m <= 300; m++) {
      const m2 = 2 * m; let aa = m * (b - m) * x / ((qam + m2) * (a + m2));
      d = 1 + aa * d; if (Math.abs(d) < 1e-300) d = 1e-300; c = 1 + aa / c; if (Math.abs(c) < 1e-300) c = 1e-300; d = 1 / d; h *= d * c;
      aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
      d = 1 + aa * d; if (Math.abs(d) < 1e-300) d = 1e-300; c = 1 + aa / c; if (Math.abs(c) < 1e-300) c = 1e-300; d = 1 / d;
      const del = d * c; h *= del; if (Math.abs(del - 1) < 3e-14) break;
    }
    return h;
  }
  function ibeta(a, b, x) {
    if (x <= 0) return 0; if (x >= 1) return 1;
    const bt = Math.exp(lnGamma(a + b) - lnGamma(a) - lnGamma(b) + a * Math.log(x) + b * Math.log(1 - x));
    return x < (a + 1) / (a + b + 2) ? bt * betacf(a, b, x) / a : 1 - bt * betacf(b, a, 1 - x) / b;
  }
  function tSf(t, df) { // P(T > t)
    const p = 0.5 * ibeta(df / 2, 0.5, df / (df + t * t));
    return t >= 0 ? p : 1 - p;
  }
  function tQuantile(p, df) { // t such that P(T <= t) = p, p > 0.5
    let lo = 0, hi = 1;
    while (tSf(hi, df) > 1 - p) hi *= 2;
    for (let i = 0; i < 100; i++) { const mid = (lo + hi) / 2; if (tSf(mid, df) > 1 - p) lo = mid; else hi = mid; }
    return (lo + hi) / 2;
  }
  const tqCache = new Map();
  function tQuantileCached(p, df) { const k = p + '|' + df; if (!tqCache.has(k)) tqCache.set(k, tQuantile(p, df)); return tqCache.get(k); }
  function rng(seed) { // mulberry32 with Box-Muller normals
    let s = seed >>> 0, spare = null;
    const u = () => { s = (s + 0x6D2B79F5) >>> 0; let t = s; t = Math.imul(t ^ (t >>> 15), t | 1); t ^= t + Math.imul(t ^ (t >>> 7), t | 61); return ((t ^ (t >>> 14)) >>> 0) / 4294967296; };
    const norm = () => { if (spare !== null) { const v = spare; spare = null; return v; }
      let a, b; do { a = u(); } while (a <= 1e-300); b = u();
      const r = Math.sqrt(-2 * Math.log(a)); spare = r * Math.sin(2 * Math.PI * b); return r * Math.cos(2 * Math.PI * b); };
    return {u, norm};
  }
  const mean = a => a.reduce((s, v) => s + v, 0) / a.length;
  const sd = a => { const m = mean(a); return Math.sqrt(a.reduce((s, v) => s + (v - m) * (v - m), 0) / (a.length - 1)); };
  // Cut-offs for one reference set x (raw signals > 0), on the raw scale.
  function cutoffs(x, alpha) {
    const n = x.length, lx = x.map(Math.log);
    const protocol = mean(x) + 3 * sd(x);
    const free = (n + 1) * alpha >= 1 - 1e-9;
    let lum;
    if (free) { const k = Math.floor(alpha * (n + 1) - 1 + 1e-9); const s = lx.slice().sort((a, b) => a - b); lum = Math.exp(s[n - k - 1]); }
    else lum = Math.exp(mean(lx) + tQuantileCached(1 - alpha, n - 1) * Math.sqrt(1 + 1 / n) * sd(lx));
    return {protocol, lum, free};
  }
  // Probability that a new negative exceeds c. shape 'lognormal': ln X ~ N(mu, sig); 'normal': X ~ N(e^mu, (sig e^mu)^2).
  function exceed(shape, mu, sig, c) {
    if (shape === 'lognormal') return c > 0 ? normSf((Math.log(c) - mu) / sig) : 1;
    const m = Math.exp(mu); return normSf((c - m) / (sig * m));
  }
  function draw(r, shape, mu, sig, n) {
    const x = new Array(n);
    for (let i = 0; i < n; i++) x[i] = shape === 'lognormal' ? Math.exp(mu + sig * r.norm()) : Math.max(1e-6, Math.exp(mu) * (1 + sig * r.norm()));
    return x;
  }
  // Expected false-positive rate of each rule, averaged over `reps` reference sets.
  function rates(shape, sig, n, alpha, reps, seed) {
    const r = rng(seed), mu = Math.log(27); let a = 0, b = 0, free = false;
    for (let i = 0; i < reps; i++) {
      const c = cutoffs(draw(r, shape, mu, sig, n), alpha); free = c.free;
      a += exceed(shape, mu, sig, c.protocol); b += exceed(shape, mu, sig, c.lum);
    }
    return {protocol: a / reps, lum: b / reps, free};
  }
  return {normSf, tSf, tQuantile, rng, cutoffs, exceed, draw, rates, mean, sd};
})();
if (typeof module !== 'undefined') module.exports = LS;
