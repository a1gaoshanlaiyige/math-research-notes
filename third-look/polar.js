/* Exact integer checks for the 1,825 tables. No DOM or packages are needed.
   To run just the checks use node polar.js polar105-star.csv.
   Facet volumes are read from the CSV, not recomputed by this file. */
"use strict";
const Polar = (() => {
  const range = n => Array.from({length:n}, (_, i) => i);
  const sum = a => a.reduce((x,y) => x+y,0);
  const gcd = (a,b) => b ? gcd(b,a%b) : Math.abs(a);
  const dims = [3,5,7], steps = [35,7,1], ids = range(105);
  const cell = t => steps.map((s,i) => Math.floor(t/s)%dims[i]);
  const axisLine = (t,a) => range(dims[a]).map(i => t+(i-cell(t)[a])*steps[a]);
  const lines = dims.flatMap((_,a) => ids.filter(t => !cell(t)[a]).map(t => axisLine(t,a)));
  const groupSize = 3628800;
  const fail = (ok, why) => { if (!ok) throw new Error(why); };
  const zeros = r => ids.filter(i => r.x[i] === 0);
  function parse(text) {
    const rows = text.trim().split(/\r?\n/);
    const header = ["orbit","support","denominator","stabilizer","active","normalized_volume"]
      .concat(ids.map(i => "n"+i)).join(",");
    fail(rows.shift() === header && rows.length === 1825, "CSV shape");
    return rows.map((raw,id) => {
      const cols = raw.split(",");
      fail(cols.length === 111 && cols.every((x,i) =>
        (i===5 && x==="") || (/^(0|[1-9]\d*)$/.test(x) && Number(x) < 1000000)), "CSV "+id);
      const [orbit,support,b,stab,active,volume,...x] = cols.map(Number);
      fail(b>0 && b<=4 && stab>=1 && stab<=2 && x.every(v => v<=3*b) &&
        (b === 1 ? cols[5] === "" : volume>0), "Range "+id);
      return {id,orbit,support,b,stab,active,volume,x};
    });
  }

  // The 48 kept roots are a tensor basis. A rank lower bound over this
  // prime field is also a lower bound over Q. All products are < 2^33.
  const prime = 65521;
  const inv = new Int32Array(prime);
  inv[1] = 1;
  for (let i=2; i<prime; i++) {
    inv[i] = prime-(Math.floor(prime/i)*inv[prime%i])%prime;
  }
  const basis = ids.map(cell).filter(c => c.every((a,i) => a<dims[i]-1));
  const roots = ids.map(t => {
    const c = cell(t);
    return Int32Array.from(basis, j => c.reduce((p,x,i) =>
      p*(x===dims[i]-1 ? -1 : Number(x===j[i])),1));
  });
  function rank(indices) {
    const pivots = [];
    let result = 0;
    for (const t of indices) {
      const row = roots[t].slice();
      for (let i=0; i<48; i++) {
        const a = row[i];
        if (!a) continue;
        const pivot = pivots[i];
        if (!pivot) {
          const k = inv[(a+prime)%prime];
          for (let j=i; j<48; j++) row[j]=(k*row[j])%prime;
          pivots[i] = row;
          result++;
          break;
        }
        for (let j=i; j<48; j++) row[j]=(row[j]-a*pivot[j])%prime;
      }
    }
    return result;
  }
  function check(r,centre) {
    const tag = " #"+r.id;
    const good = lines.filter(l => sum(l.map(i => r.x[i]))===l.length*r.b).length;
    fail(good===71, "Margins"+tag);
    fail(r.x.reduce(gcd,r.b)===1,"Denominator"+tag);
    const active = zeros(r), common = active.filter(i => centre.x[i]===0);
    fail(active.length===r.active && centre.active-common.length===r.support,"Support"+tag);
    const full = rank(active), shared = r.id ? rank(common) : full;
    fail(full===48 && shared===(r.id?47:48),"Rank"+tag);
    // For a noncentral row, distinctness plus the common hyperplanes of
    // rank 47 puts the two vertices on a one-dimensional face.
    if (r.id) fail(r.support>=1 && r.support<=5,"Adjacent"+tag);
    return {good,full,shared};
  }

  // Compare all 3! 5! orders, with no slice-sorting shortcut. Sorting
  // columns handles the last 7! permutations including repeated columns.
  const perms = a => a.length<2 ? [a] :
    a.flatMap(x => perms(a.filter(y => x!==y)).map(p => [x,...p]));
  const orders = perms(range(3)).flatMap(a => perms(range(5)).map(b =>
    a.flatMap(i => b.map(j => 35*i+7*j))));
  function canonical(r) {
    const chars = r.x.map(v => String.fromCharCode(65+v));
    let best = null, count = 0;
    const columns = Array(7);
    for (const p of orders) {
      for (let k=0;k<7;k++) {
        let s = "";
        for (let i=0;i<15;i++) s+=chars[p[i]+k];
        columns[k]=s;
      }
      columns.sort();
      const key = columns.join("");
      if (best===null || key<best) {best=key;count=0;}
      if (best===key) {
        let run = 1, factor = 1;
        for (let j=1; j<7; j++) {
          if (columns[j]===columns[j-1]) factor*=++run;
          else run=1;
        }
        count+=factor;
      }
    }
    return [r.b+"-"+best,count];
  }
  function audit(rows) {
    const keys = new Map(), idsSeen = new Map(), raw = new Set();
    const byHeight = [0,0,0,0,0], orbits = [0,0,0,0,0];
    let lower=0, total=0, nonintegral=0;
    function add(r) {
      check(r,rows[0]);
      const encoded = r.b+"-"+r.x.join(",");
      fail(!raw.has(encoded),"Repeated endpoint #"+r.id);
      raw.add(encoded);
      const [key,size] = canonical(r);
      fail(r.stab===size,"Stabilizer #"+r.id);
      if (r.id) byHeight[r.b]++;
      fail((r.id===0)===(r.orbit===0),"Centre");
      if (keys.has(key)) {
        const z = keys.get(key);
        fail(r.orbit===z.orbit && r.volume===z.volume,"Reused orbit #"+r.id);
        return;
      }
      fail(!idsSeen.has(r.orbit),"Orbit collision #"+r.id);
      keys.set(key,r);
      idsSeen.set(r.orbit,key);
      if (r.id) orbits[r.b]++;
      const vertices = groupSize/size;
      total += vertices;
      if (r.b>1) nonintegral+=vertices;
      lower+=vertices*(r.b-1)*r.volume;
    }
    function finish() {
      fail(raw.size===1825 && keys.size===1806,"Orbit counts");
      fail(byHeight.slice(1).join()==="756,917,136,15","Neighbour histogram");
      fail(orbits.slice(1).join()==="739,915,136,15","Orbit histogram");
      fail(nonintegral===3871929600 && total===6542726400 && lower===401577523200,"Sum");
      return {distinct:raw.size,classes:keys.size,byHeight,orbits,nonintegral,total,lower};
    }
    return {add,finish};
  }
  return {parse,check,audit,cell,axisLine,gcd,sum,groupSize};
})();
if (typeof module !== "undefined" && module.exports) {
  module.exports = Polar;
  if (require.main === module) {
    const rows = Polar.parse(require("node:fs").readFileSync(process.argv[2],"utf8"));
    const a = Polar.audit(rows);
    rows.forEach(a.add);
    console.log(a.finish());
  }
}
