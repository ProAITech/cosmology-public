/* The sky on the front page: 90,000 radio sources from SPICE-RACS DR2 (assets/sky.bin, written by tools/site_sky.py),
   seen from Earth, so east is to the left.  Drag, swipe sideways or use the arrow keys to turn it. */
(function () {
  'use strict';
  var box = document.getElementById('globe'), cv = document.getElementById('sky'), pinBox = document.getElementById('pins'),
      out = document.getElementById('readout'), btn = document.getElementById('spin'), poster = document.getElementById('poster');
  if (!box) return;
  var gl = cv.getContext('webgl', {antialias: false, alpha: true, premultipliedAlpha: true});
  function fallback() { cv.hidden = true; poster.hidden = false; out.textContent = ''; }
  if (!gl) { fallback(); return; }
  var D = Math.PI / 180, ra0 = 236 * D, dec0 = -4 * D, still = matchMedia('(prefers-reduced-motion: reduce)').matches,
      spinning = !still, visible = true, drag = null, vel = 0, size = 0, dpr = 1, S = null, N = 0, mouse = null, frame = 0, last = 0;

  var vs = 'attribute vec4 p;uniform mat3 m;uniform float s;varying float r;varying float z;void main(){vec3 q=m*p.xyz;z=q.z;r=p.w;' +
           'gl_Position=vec4(q.xy*0.94,0.0,1.0);gl_PointSize=z<0.0?0.0:s*(0.8+0.9*abs(r));}',
      fs = 'precision mediump float;varying float r;varying float z;void main(){if(z<0.0)discard;vec2 d=gl_PointCoord-0.5;float a=1.0-smoothstep(0.28,0.5,length(d));' +
           'vec3 c=r>0.0?vec3(0.95,0.56,0.22):vec3(0.32,0.65,0.95);float k=a*(0.32+0.68*abs(r))*(0.35+0.65*smoothstep(0.0,0.45,z));gl_FragColor=vec4(c*k,k);}';
  function sh(t, src) { var o = gl.createShader(t); gl.shaderSource(o, src); gl.compileShader(o); return o; }
  var pr = gl.createProgram(); gl.attachShader(pr, sh(gl.VERTEX_SHADER, vs)); gl.attachShader(pr, sh(gl.FRAGMENT_SHADER, fs)); gl.linkProgram(pr);
  if (!gl.getProgramParameter(pr, gl.LINK_STATUS)) { fallback(); return; }
  gl.useProgram(pr); gl.enable(gl.BLEND); gl.blendFunc(gl.ONE, gl.ONE_MINUS_SRC_ALPHA);
  var um = gl.getUniformLocation(pr, 'm'), us = gl.getUniformLocation(pr, 's'), ap = gl.getAttribLocation(pr, 'p');

  // rows: screen right (west), screen up (north), towards the viewer
  function basis() {
    var ca = Math.cos(ra0), sa = Math.sin(ra0), cd = Math.cos(dec0), sd = Math.sin(dec0);
    return [[sa, -ca, 0], [-sd * ca, -sd * sa, cd], [cd * ca, cd * sa, sd]];
  }
  function vec(ra, dec) { return [Math.cos(dec) * Math.cos(ra), Math.cos(dec) * Math.sin(ra), Math.sin(dec)]; }
  function dot(a, b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

  var pins = JSON.parse(document.getElementById('pin-data').textContent).map(function (p) {
    var e = document.createElement(p[3] ? 'a' : 'span'); e.className = 'pin'; e.textContent = p[0]; if (p[3]) e.href = p[3];
    pinBox.appendChild(e); return {el: e, v: vec(p[1] * D, p[2] * D)};
  });

  function draw() {
    var B = basis();
    gl.viewport(0, 0, cv.width, cv.height); gl.clearColor(0, 0, 0, 0); gl.clear(gl.COLOR_BUFFER_BIT);
    gl.uniformMatrix3fv(um, false, [B[0][0], B[1][0], B[2][0], B[0][1], B[1][1], B[2][1], B[0][2], B[1][2], B[2][2]]);
    gl.uniform1f(us, Math.max(1.5, size / 330) * dpr); gl.drawArrays(gl.POINTS, 0, N);
    pins.forEach(function (p) {
      var x = dot(B[0], p.v), y = dot(B[1], p.v), z = dot(B[2], p.v), on = z > 0.28, flip = x > 0;
      p.el.style.transform = 'translate(' + (size / 2 * (1 + 0.94 * x)).toFixed(1) + 'px,' + (size / 2 * (1 - 0.94 * y)).toFixed(1) + 'px)' + (flip ? ' translateX(-100%)' : ''); p.el.classList.toggle('flip', flip);
      p.el.classList.toggle('off', !on); if (p.el.href) p.el.tabIndex = on ? 0 : -1;
    });
    if (mouse) read(B);
  }
  // what the sources within 6 degrees of the pointer say
  function read(B) {
    var x = (mouse[0] / size * 2 - 1) / 0.94, y = (1 - mouse[1] / size * 2) / 0.94, q = x * x + y * y;
    if (q > 0.98) { out.textContent = 'Drag to turn the sky.'; return; }
    var z = Math.sqrt(1 - q), a = B[0][0] * x + B[1][0] * y + B[2][0] * z, b = B[0][1] * x + B[1][1] * y + B[2][1] * z, c = B[0][2] * x + B[1][2] * y + B[2][2] * z,
        lim = Math.cos(6 * D), n = 0, up = 0;
    for (var i = 0; i < N; i++) { var j = 4 * i; if (S[j] * a + S[j + 1] * b + S[j + 2] * c > lim) { n++; if (S[j + 3] > 0) up++; } }
    if (n < 15) { out.textContent = 'Around the pointer: too few sources measured to say.'; return; }
    var t = Math.round(100 * up / n);
    out.textContent = 'Around the pointer: ' + n + ' sources, ' + (t >= 50 ? t + '% with the field towards us.' : (100 - t) + '% with the field away from us.');
  }
  function resize() {
    size = box.clientWidth; dpr = Math.min(2, window.devicePixelRatio || 1);
    cv.width = cv.height = Math.round(size * dpr); ask();
  }
  function ask() { if (!frame) frame = requestAnimationFrame(tick); }
  function tick(t) {
    frame = 0; var dt = Math.min(50, t - last || 16); last = t;
    if (spinning && visible && !drag && !box.contains(document.activeElement)) ra0 += dt * 0.00005;
    if (!drag && Math.abs(vel) > 1e-5) { ra0 += vel * dt; vel *= Math.pow(0.994, dt); }
    if (S) draw();
    if (visible && !document.hidden && (spinning || Math.abs(vel) > 1e-5)) ask();
  }
  cv.addEventListener('pointerdown', function (e) { drag = [e.clientX, e.clientY, e.timeStamp]; vel = 0; cv.setPointerCapture(e.pointerId); box.classList.add('held'); });
  cv.addEventListener('pointermove', function (e) {
    var r = cv.getBoundingClientRect(); mouse = [e.clientX - r.left, e.clientY - r.top];
    if (drag) {
      var k = 2.1 / size, dx = e.clientX - drag[0], dy = e.clientY - drag[1], dt = Math.max(1, e.timeStamp - drag[2]);
      ra0 += dx * k; dec0 = Math.max(-1.45, Math.min(1.2, dec0 + dy * k)); vel = still ? 0 : dx * k / dt * 0.6; drag = [e.clientX, e.clientY, e.timeStamp];
    }
    ask();
  });
  function drop() { drag = null; box.classList.remove('held'); ask(); }
  cv.addEventListener('pointerup', drop); cv.addEventListener('pointercancel', drop);
  cv.addEventListener('pointerleave', function () { if (!drag) { mouse = null; out.textContent = 'Drag to turn the sky.'; } });
  cv.addEventListener('keydown', function (e) {
    var s = 6 * D, k = {ArrowLeft: [-s, 0], ArrowRight: [s, 0], ArrowUp: [0, s], ArrowDown: [0, -s]}[e.key]; if (!k) return;
    e.preventDefault(); ra0 += k[0]; dec0 = Math.max(-1.45, Math.min(1.2, dec0 + k[1])); ask();
  });
  btn.hidden = false; btn.textContent = spinning ? 'Pause' : 'Turn';
  btn.addEventListener('click', function () { spinning = !spinning; btn.textContent = spinning ? 'Pause' : 'Turn'; ask(); });
  if ('IntersectionObserver' in window) new IntersectionObserver(function (e) { visible = e[0].isIntersecting; if (visible) ask(); }).observe(box);
  document.addEventListener('visibilitychange', ask);
  if ('ResizeObserver' in window) new ResizeObserver(resize).observe(box); else addEventListener('resize', resize);
  cv.addEventListener('webglcontextlost', function (e) { e.preventDefault(); fallback(); });

  fetch('assets/sky.bin').then(function (r) { if (!r.ok) throw 0; return r.arrayBuffer(); }).then(function (b) {
    var d = new DataView(b); N = Math.floor(b.byteLength / 5); S = new Float32Array(4 * N);
    for (var i = 0; i < N; i++) {
      var a = d.getUint16(5 * i, true) / 65535 * 2 * Math.PI, s = d.getUint16(5 * i + 2, true) / 65535 * 2 - 1, c = Math.sqrt(1 - s * s);
      S[4 * i] = c * Math.cos(a); S[4 * i + 1] = c * Math.sin(a); S[4 * i + 2] = s; S[4 * i + 3] = d.getInt8(5 * i + 4) / 127;
    }
    gl.bindBuffer(gl.ARRAY_BUFFER, gl.createBuffer()); gl.bufferData(gl.ARRAY_BUFFER, S, gl.STATIC_DRAW);
    gl.enableVertexAttribArray(ap); gl.vertexAttribPointer(ap, 4, gl.FLOAT, false, 0, 0);
    box.classList.add('ready'); resize(); window.__skyReady = true;
  }).catch(fallback);
})();
