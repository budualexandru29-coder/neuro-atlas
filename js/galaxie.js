/* Fundalul galactic. Un disc cu două brațe principale și unghi de înfășurare de 12,5°, ca în Calea Lactee, desenat ca un gradient moale,
   peste care stau stele reale din jurul centrului galactic (catalogul Hipparcos). Ceața se calculează la rezoluție mică, deci costă puțin și pe telefon.
   `m` este starea muzicii, 0..1 pentru fiecare strat; vine din js/ambient.js. */
const V_TOT = `#version 300 es
void main(){ vec2 p=vec2((gl_VertexID<<1)&2,gl_VertexID&2); gl_Position=vec4(p*2.-1.,0.,1.); }`;
const F_CEATA = `#version 300 es
precision highp float; out vec4 o;
uniform vec2 rez,centru,par; uniform float rot,flux,incl,oblic,unit,nuanta,val,valR; uniform vec4 m; /* m: adanc, pad, voce, vant */
float h(vec2 p){ p=fract(p*vec2(.1031,.1030)); p+=dot(p,p.yx+33.33); return fract((p.x+p.y)*p.x*7.13); }
float n(vec2 p){ vec2 i=floor(p),f=fract(p); f=f*f*(3.-2.*f); return mix(mix(h(i),h(i+vec2(1,0)),f.x),mix(h(i+vec2(0,1)),h(i+vec2(1,1)),f.x),f.y); }
float fbm(vec2 p){ float a=.5,s=0.; for(int i=0;i<4;i++){ s+=a*n(p); p=mat2(1.6,1.2,-1.2,1.6)*p+17.3; a*=.5; } return s; }
void main(){
  vec2 p=(gl_FragCoord.xy-centru*rez)/unit+par; float c=cos(oblic),s=sin(oblic); p=mat2(c,-s,s,c)*p;
  vec2 d=vec2(p.x,p.y*incl)/(1.+.05*m.x); float r=length(d)+1e-4, cr=cos(rot),sr=sin(rot); vec2 q=mat2(cr,-sr,sr,cr)*d;
  vec2 w=vec2(fbm(q*1.7+vec2(flux,3.1)),fbm(q*1.7+vec2(8.7,-flux)))-.5;                 /* curgerea lentă a gazului */
  vec2 e=q+w*(.55+.3*m.w); e+=(vec2(fbm(e*4.6-flux*.6),fbm(e*4.6+31.+flux*.5))-.5)*.2; float re=length(e)+1e-4, faza=2.*(atan(e.y,e.x)-log(re)/tan(.2182));
  float brat=.5+.5*cos(faza), praf=.5+.5*cos(faza-1.3), g=fbm(e*3.1+w*2.+flux*.35), fir=fbm(e*vec2(8.,8.)+w*5.-flux*.5);
  float nor=smoothstep(.22,.8,g), disc=exp(-re*1.15), arme=(.13+.95*pow(brat,1.5))*disc*smoothstep(.0,.36,re)*(.22+1.5*nor)*(.55+.9*fir);
  float miez=exp(-r*r*16.)*.75+exp(-r*3.6)*.62, halo=exp(-length(p)*.95)*(.25+1.05*fbm(p*1.3-w*1.5+flux*.2));
  arme*=1.-.6*pow(praf,2.5)*smoothstep(.1,.5,re)*(.4+fir);
  float inel=val*exp(-pow((r-valR)*5.5,2.));                                             /* valul care pleacă din miez la schimbarea acordului */
  vec3 rece=mix(vec3(.05,.23,.42),vec3(.14,.13,.46),nuanta), cald=mix(vec3(.30,.20,.66),vec3(.42,.17,.50),nuanta), lum=mix(vec3(.62,.60,.92),vec3(.86,.62,.80),nuanta);
  vec3 k=rece*halo*(.36+.62*m.z)+mix(rece*1.25,cald,smoothstep(.9,.15,re)+.25*g)*arme*(.85+1.75*m.y)+lum*miez*(.20+.40*m.x)+mix(cald,lum,.35)*inel*(.12+.6*(arme+halo));
  k*=.95/(1.+.55*k); o=vec4(sqrt(clamp(k,0.,1.)),1.);
}`;
const F_FINAL = `#version 300 es
precision highp float; out vec4 o; uniform sampler2D t; uniform vec2 rez; uniform float put; uniform float sm;
float h(vec2 p){ vec3 a=fract(vec3(p.xyx)*.1031); a+=dot(a,a.yzx+33.33); return fract((a.x+a.y)*a.z); }
void main(){ vec2 u=gl_FragCoord.xy/rez, s=1./vec2(textureSize(t,0));
  vec3 c=texture(t,u).rgb*.4+(texture(t,u+s*vec2(.75,.4)).rgb+texture(t,u+s*vec2(-.4,.75)).rgb+texture(t,u+s*vec2(-.75,-.4)).rgb+texture(t,u+s*vec2(.4,-.75)).rgb)*.15;
  c=c*c*put; c=vec3(.0196,.0275,.051)+c*(1.-.35*dot(u-.5,u-.5)*2.);
  o=vec4(c+(h(gl_FragCoord.xy+sm)+h(gl_FragCoord.yx+sm+71.)-1.)/255.,1.); }`;          /* zgomotul de un nivel ascunde treptele gradientului */
const V_STEA = `#version 300 es
precision highp float; layout(location=0) in vec2 a; layout(location=1) in vec2 b; layout(location=2) in vec3 cul; out vec3 k; out float raza;
uniform vec2 rez,centru,par; uniform float unit,rot,t,dpr,scan;
void main(){ float c=cos(rot),s=sin(rot); vec2 p=mat2(c,s,-s,c)*(a*1.7)-par*.45; gl_Position=vec4((centru+p*unit/rez)*2.-1.,0.,1.);
  float l=pow(10.,-.4*(b.x-3.2)); float sc=1.-scan*(.5+.5*sin(t*(.7+fract(b.y*7.7)*1.9)+b.y*40.)); raza=clamp(1.1+1.15*pow(l,.42),1.2,5.2)*dpr; gl_PointSize=raza*2.; k=cul*clamp(.16+.62*pow(l,.5),0.,1.)*sc; }`;
const F_STEA = `#version 300 es
precision highp float; in vec3 k; in float raza; out vec4 o; void main(){ float d=length(gl_PointCoord-.5)*2.; o=vec4(k*(exp(-d*d*5.5)-.004),1.); }`;
/* stelele aprinse de clopote și dârele: x, y în pixeli, mărime, intensitate, culoare, formă */
const V_LUM = `#version 300 es
precision highp float; layout(location=0) in vec4 a; layout(location=1) in vec4 b; out vec4 k; uniform vec2 rez; void main(){ gl_Position=vec4(a.xy/rez*2.-1.,0.,1.); gl_PointSize=a.z; k=vec4(b.rgb*a.w,b.a); }`;
const F_LUM = `#version 300 es
precision highp float; in vec4 k; out vec4 o; void main(){ vec2 p=(gl_PointCoord-.5)*2.; float d=length(p), g=exp(-d*d*90.)*1.3+exp(-d*7.)*.42;
  float raze=(exp(-abs(p.x)*70.)*exp(-abs(p.y)*5.)+exp(-abs(p.y)*70.)*exp(-abs(p.x)*5.))*.5, inel=exp(-pow((d-k.a)*13.,2.))*.22*(1.-k.a);
  o=vec4(k.rgb*(k.a<0.?exp(-d*d*6.)*.5:g+raze+inel)*smoothstep(1.,.7,d),1.); }`;

/* culoarea stelei din indicele B-V: temperatura după Ballesteros 2012, apoi o aproximare a corpului negru */
function culoareStea(bv) { const T = 4600 * (1 / (.92 * bv + 1.7) + 1 / (.92 * bv + .62)) / 100, c = x => Math.min(1, Math.max(0, x / 255)); return [T <= 66 ? 1 : c(329.7 * (T - 60) ** -.1332), T <= 66 ? c(99.47 * Math.log(T) - 161.1) : c(288.1 * (T - 60) ** -.0755), T >= 66 ? 1 : c(138.5 * Math.log(T - 10) - 305)].map(x => .35 + .65 * x); }

export class Galaxie {
  constructor(cv) {
    const g = cv.getContext('webgl2', { alpha: false, antialias: false, depth: false, powerPreference: 'low-power' }); if (!g) throw new Error('fără WebGL 2');
    this.cv = cv; this.g = g; this.rot = 0; this.flux = 0; this.rotS = 0; this.lum = []; this.dare = []; this.nr = 0; this.stele = null; this.put = 1; this.leg();
  }
  leg() {
    const g = this.g, pr = (v, f) => { const p = g.createProgram(); for (const [t, s] of [[g.VERTEX_SHADER, v], [g.FRAGMENT_SHADER, f]]) { const x = g.createShader(t); g.shaderSource(x, s); g.compileShader(x); if (!g.getShaderParameter(x, g.COMPILE_STATUS) && !g.isContextLost()) throw new Error(g.getShaderInfoLog(x)); g.attachShader(p, x); } g.linkProgram(p); const u = {}; for (let i = 0; i < (g.getProgramParameter(p, g.ACTIVE_UNIFORMS) || 0); i++) { const a = g.getActiveUniform(p, i); u[a.name] = g.getUniformLocation(p, a.name); } return { p, u }; };
    this.pC = pr(V_TOT, F_CEATA); this.pF = pr(V_TOT, F_FINAL); this.pS = pr(V_STEA, F_STEA); this.pL = pr(V_LUM, F_LUM);
    this.gol = g.createVertexArray(); this.tx = g.createTexture(); this.fb = g.createFramebuffer(); this.vS = g.createVertexArray(); this.vL = g.createVertexArray(); this.bL = g.createBuffer();
    g.bindVertexArray(this.vL); g.bindBuffer(g.ARRAY_BUFFER, this.bL); g.bufferData(g.ARRAY_BUFFER, 96 * 32, g.DYNAMIC_DRAW); for (const i of [0, 1]) { g.enableVertexAttribArray(i); g.vertexAttribPointer(i, 4, g.FLOAT, false, 32, i * 16); } g.bindVertexArray(null);
    this.W = 0; if (this.brut) this.puneStele(this.brut);
  }
  puneStele(buf) {
    this.brut = buf; const v = new DataView(buf), n = buf.byteLength / 6, d = new Float32Array(n * 7); this.stele = d; this.nS = n;
    for (let i = 0; i < n; i++) d.set([v.getInt16(i * 6, true) / 20000, v.getInt16(i * 6 + 2, true) / 20000, v.getUint8(i * 6 + 4) / 25 - 2, (i * .6180339) % 1, ...culoareStea(v.getUint8(i * 6 + 5) / 100 - .4)], i * 7);
    const g = this.g; g.bindVertexArray(this.vS); g.bindBuffer(g.ARRAY_BUFFER, g.createBuffer()); g.bufferData(g.ARRAY_BUFFER, d, g.STATIC_DRAW); [[0, 2, 0], [1, 2, 8], [2, 3, 16]].forEach(([i, k, o]) => { g.enableVertexAttribArray(i); g.vertexAttribPointer(i, k, g.FLOAT, false, 28, o); }); g.bindVertexArray(null);
  }
  dim(w, h, dpr) {
    const g = this.g, W = Math.round(w * dpr), H = Math.round(h * dpr); if (W === this.W && H === this.H) return; this.W = this.cv.width = W; this.H = this.cv.height = H; this.dpr = dpr;
    const k = 300 / Math.max(W, H); this.cw = Math.max(2, Math.round(W * k)); this.ch = Math.max(2, Math.round(H * k)); this.port = h > w; this.unit = this.port ? H * .46 : Math.min(W * .4, H * .72);
    g.bindTexture(g.TEXTURE_2D, this.tx); g.texImage2D(g.TEXTURE_2D, 0, g.RGBA8, this.cw, this.ch, 0, g.RGBA, g.UNSIGNED_BYTE, null); for (const [a, b] of [[g.TEXTURE_MIN_FILTER, g.LINEAR], [g.TEXTURE_MAG_FILTER, g.LINEAR], [g.TEXTURE_WRAP_S, g.CLAMP_TO_EDGE], [g.TEXTURE_WRAP_T, g.CLAMP_TO_EDGE]]) g.texParameteri(g.TEXTURE_2D, a, b);
    g.bindFramebuffer(g.FRAMEBUFFER, this.fb); g.framebufferTexture2D(g.FRAMEBUFFER, g.COLOR_ATTACHMENT0, g.TEXTURE_2D, this.tx, 0); g.bindFramebuffer(g.FRAMEBUFFER, null);
  }
  /* poziția pe ecran a unei stele din catalog, în pixeli ai pânzei */
  loc(i) { const d = this.stele, x = d[i * 7] * 1.7, y = d[i * 7 + 1] * 1.7, c = Math.cos(this.rotS), s = Math.sin(this.rotS); return [(this.cx * this.W) + (c * x - s * y - this.px * .45) * this.unit, (this.cy * this.H) + (s * x + c * y - this.py * .45) * this.unit]; }
  /* un clopot aprinde steaua reală cea mai apropiată de locul dat de poziția lui stereo și de înălțimea notei */
  clopot(pan, inalt, tarie, nuanta) {
    if (!this.stele || !this.W) return; const X = (.5 + pan * .46) * this.W, Y = (.12 + .78 * inalt) * this.H; let b = 0, bd = 1e12;
    for (let i = 0; i < Math.min(this.nS, 1500); i++) { const [x, y] = this.loc(i), d = (x - X) ** 2 + (y - Y) ** 2; if (d < bd) { bd = d; b = i; } }
    const k = this.stele.subarray(b * 7 + 4, b * 7 + 7); this.lum.push({ i: b, t: 0, v: tarie, k: [k[0] * (.75 + .25 * nuanta), k[1] * .86, Math.min(1, k[2] * 1.1)] }); if (this.lum.length > 24) this.lum.shift();
  }
  dara(pan, dur) { this.dare.push({ t: 0, dur, x: .5 + pan * .4, s: pan > 0 ? -1 : 1 }); }
  /* m: starea muzicii; par: paralaxa camerei; dt în secunde */
  pas(dt, m, par) {
    const g = this.g; if (!this.W || g.isContextLost()) return; this.nr++; const { W, H, unit } = this; this.cx = .5; this.cy = this.port ? .53 : .52; [this.px, this.py] = par;
    this.rot -= dt * (.009 + .034 * m.pad + .03 * m.val); this.rotS -= dt * (.0012 + .0035 * m.pad); this.flux += dt * (.012 + .06 * m.vant + .02 * m.voce); this.t = (this.t || 0) + dt;
    g.disable(g.BLEND); g.bindVertexArray(this.gol); g.useProgram(this.pC.p); let u = this.pC.u; g.bindFramebuffer(g.FRAMEBUFFER, this.fb); g.viewport(0, 0, this.cw, this.ch);
    g.uniform2f(u.rez, this.cw, this.ch); g.uniform2f(u.centru, this.cx, this.cy); g.uniform2f(u.par, par[0], par[1]); g.uniform1f(u.unit, unit * this.cw / W); g.uniform1f(u.rot, this.rot); g.uniform1f(u.flux, this.flux); g.uniform1f(u.incl, 1.75); g.uniform1f(u.oblic, this.port ? 1.02 : .42); g.uniform1f(u.nuanta, m.nuanta); g.uniform1f(u.val, m.val); g.uniform1f(u.valR, m.valR); g.uniform4f(u.m, m.adanc, m.pad, m.voce, m.vant); g.drawArrays(g.TRIANGLES, 0, 3);
    g.bindFramebuffer(g.FRAMEBUFFER, null); g.viewport(0, 0, W, H); g.useProgram(this.pF.p); u = this.pF.u; g.bindTexture(g.TEXTURE_2D, this.tx); g.uniform1i(u.t, 0); g.uniform2f(u.rez, W, H); g.uniform1f(u.put, this.put); g.uniform1f(u.sm, this.nr % 61); g.drawArrays(g.TRIANGLES, 0, 3);
    g.enable(g.BLEND); g.blendFunc(g.ONE, g.ONE);
    if (this.stele) { g.useProgram(this.pS.p); u = this.pS.u; g.bindVertexArray(this.vS); g.uniform2f(u.rez, W, H); g.uniform2f(u.centru, this.cx, this.cy); g.uniform2f(u.par, par[0], par[1]); g.uniform1f(u.unit, unit); g.uniform1f(u.rot, this.rotS); g.uniform1f(u.t, this.t % 3600); g.uniform1f(u.dpr, this.dpr); g.uniform1f(u.scan, .15 + .55 * m.vant); g.drawArrays(g.POINTS, 0, this.nS); }
    const d = [], px = Math.min(W, H);
    this.lum = this.lum.filter(l => { l.t += dt; if (l.t > 4.5) return false; const [x, y] = this.loc(l.i), e = Math.min(1, l.t / .07) * Math.exp(-l.t * 1.05), z = px * (.085 + .13 * l.v); d.push(x, y, z, e * (.35 + .75 * l.v), ...l.k, Math.min(.96, .1 + l.t * .26)); return true; });
    this.dare = this.dare.filter(a => { a.t += dt; if (a.t > a.dur + 1.2) return false; for (let i = 0; i < 26; i++) { const q = (a.t - i * .045) / a.dur; if (q < 0 || q > 1) continue; const f = Math.sin(Math.PI * q) * (1 - i / 26) ** 1.6; d.push(W * (a.x + a.s * .16 * q), H * (.93 - .5 * Math.sqrt(q)), this.dpr * (7 - i * .15), f * .95, .62, .82, 1, -1); } return true; });
    if (d.length) { g.useProgram(this.pL.p); g.bindVertexArray(this.vL); g.uniform2f(this.pL.u.rez, W, H); g.bindBuffer(g.ARRAY_BUFFER, this.bL); g.bufferSubData(g.ARRAY_BUFFER, 0, new Float32Array(d.slice(0, 96 * 8))); g.drawArrays(g.POINTS, 0, Math.min(96, d.length / 8)); }
    g.bindVertexArray(null);
  }
}
