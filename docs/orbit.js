/* Circadian Molecular Orbit. The four forms are conceptual illustrations. */
(() => {
  "use strict";

  const canvas = document.getElementById("orbit-canvas");
  const stage = document.getElementById("orbit-stage");
  if (!canvas || !stage) return;

  const controls = [...document.querySelectorAll("[data-orbit-phase]")];
  const toggle = document.getElementById("orbit-toggle");
  const label = document.getElementById("orbit-phase-label");
  const names = ["Rhythm", "Perturbation", "Expression", "Scoring"];
  const motion = window.matchMedia("(prefers-reduced-motion: reduce)");
  const twoPi = Math.PI * 2;
  const phaseSeconds = 5.5;
  const compact = stage.clientWidth < 540 || (navigator.hardwareConcurrency || 8) <= 4;
  const strandCount = compact ? 50 : 90;
  const samplesPerStrand = compact ? 286 : 462;
  const pointCount = strandCount * samplesPerStrand;
  const weights = new Float32Array([1, 0, 0, 0]);
  const pointer = { x: 0, y: 0, targetX: 0, targetY: 0 };
  let gl, program, uniforms;
  let frame = 0, previous = 0, time = 0, cycle = 0;
  let shownPhase = -1, transition = null, paused = false, onScreen = true;
  let dpr = 1, quality = 1, slowFrames = 0;

  // Each particle has stable coordinates on all four shapes. Easing coefficients
  // blend those coordinates directly on the GPU, including interrupted morphs.
  const vertexSource = `
    precision highp float;
    attribute vec4 aSeed;
    attribute vec4 aMatrix;
    attribute vec4 aMark;
    uniform vec4 uWeights;
    uniform vec2 uClip, uPointer;
    uniform float uTime, uDpr, uGrain;
    varying vec3 vColor;
    varying float vOpacity;

    vec2 turn(vec2 p, float angle) {
      float c = cos(angle), s = sin(angle);
      return vec2(c*p.x - s*p.y, s*p.x + c*p.y);
    }
    vec3 ribbon(float phaseSlip) {
      float t = aSeed.x, s = aSeed.y, kind = aSeed.z;
      float phase = t + .10*sin(uTime*.20) + phaseSlip*(
        .30*sin(2.*t - uTime*.43) + .34*s*cos(t + uTime*.28));
      float radius = 1. + .24*s + .062*cos(3.*phase + .8*s);
      float height = .29*sin(2.*phase + .85*s + uTime*.17)
                   + .12*s*cos(phase) + .024*sin(5.*phase - uTime*.5);
      radius += phaseSlip*(.13*cos(3.*phase - uTime*.40)
                + .12*s*sin(2.*phase + 1.8*s));
      height += phaseSlip*(.31*sin(3.*phase + 1.85*s - uTime*.34)
                + .12*s*cos(5.*phase + uTime*.5));
      // Detached hairline isochrons delineate the envelope of the ribbon.
      radius += kind*.075;
      height += kind*.035*cos(phase*2. + .4);
      vec3 p = vec3(radius*cos(phase), radius*sin(phase), height);
      p.yz = turn(p.yz, .86 + .055*sin(uTime*.13));
      p.xy = turn(p.xy, .39 + .045*sin(uTime*.16));
      return p;
    }
    void main() {
      vec3 matrix = aMatrix.xyz*1.08;
      matrix.yz = turn(matrix.yz, -.25 + .055*sin(uTime*.17));
      matrix.xz = turn(matrix.xz, -.27 + .07*cos(uTime*.2));
      matrix.xy = turn(matrix.xy, .15);
      vec3 mark = vec3(aMark.xy, aMark.z);
      mark.xz = turn(mark.xz, .055*sin(uTime*.24));
      vec3 p = ribbon(0.)*uWeights.x + ribbon(1.)*uWeights.y
               + matrix*uWeights.z + mark*uWeights.w;
      p.xz = turn(p.xz, uPointer.x*.14);
      p.yz = turn(p.yz, uPointer.y*.105);
      p.xy += uPointer*(.018 + .016*p.z);
      float perspective = 4.8/(4.8 - p.z);
      vec2 clip = p.xy*uClip*perspective;
      // Keep the tips of the perturbed orbit inside short landscape canvases.
      // The interior retains its natural projection and edge easing is smooth.
      float edge = max(abs(clip.x), abs(clip.y));
      float overshoot = max(edge-.86, 0.);
      float fitted = edge - overshoot + overshoot/(1. + overshoot/.13);
      clip *= fitted/max(edge,.00001);
      gl_Position = vec4(clip, 0., 1.);

      float wave = pow(.5 + .5*cos(2.*aSeed.x - uTime*.87 + aSeed.y*1.6), 12.);
      float spectral = .5 + .5*sin(aSeed.x -.65 + aSeed.y*.42);
      spectral = mix(spectral, smoothstep(-.85,.85,.54*aMatrix.x + 1.13*aMatrix.z), uWeights.z);
      spectral = mix(spectral, smoothstep(-1.,1.,aMark.x), uWeights.w);
      vec3 teal = vec3(.17,.89,.80);
      vec3 blue = vec3(.42,.61,.98);
      vec3 violet = vec3(.72,.63,.99);
      vec3 pearl = vec3(.86,.96,.92);
      vec3 ink = mix(mix(teal, blue, smoothstep(.23,.72,spectral)),
                     violet, smoothstep(.66,1.,spectral));
      float lit = clamp(.16 + .36*p.z + .28*wave + .22*aSeed.w, 0., .83);
      vColor = mix(ink, pearl, lit);
      float depth = clamp(.76 + .31*p.z, .42, 1.);
      float ridge = .85 + .15*cos(aSeed.y*14.4);
      float opacity = (.40 + .39*aSeed.w + .20*wave)*depth*ridge;
      opacity *= mix(1., .43, aSeed.z);
      opacity = mix(opacity, (.34 + .59*aMatrix.w)*(.73 + .24*matrix.z), uWeights.z);
      opacity = mix(opacity, aMark.w*(.19 + .21*aSeed.w), uWeights.w);
      vOpacity = opacity;
      float size = (1.05 + .67*aSeed.w + .37*wave)*uGrain*perspective;
      gl_PointSize = clamp(size, .8, 2.8)*uDpr;
    }
  `;
  const fragmentSource = `
    precision mediump float;
    varying vec3 vColor;
    varying float vOpacity;
    void main() {
      vec2 coord = gl_PointCoord*2. - 1.;
      float radius = dot(coord,coord);
      float cover = 1. - smoothstep(.12, 1., radius);
      gl_FragColor = vec4(vColor, cover*vOpacity);
    }
  `;

  function grain(index, salt) {
    // Deterministic, stateless integer mixing keeps the free grains repeatable.
    let value = Math.imul(index + salt, 0x45d9f3b);
    value = Math.imul(value ^ (value >>> 16), 0x45d9f3b);
    return ((value ^ (value >>> 16)) >>> 0) / 4294967296;
  }

  function bezier(a, b, c, d, t) {
    const k = 1 - t;
    return k*k*k*a + 3*k*k*t*b + 3*k*t*t*c + t*t*t*d;
  }

  // The dial, ticks, two nodes, and three cubic segments trace CircScore's
  // own 256-unit clock-and-wave mark in assets/circscore-logo.svg.
  const waveSegments = [
    [70,134, 89,134, 94,95, 113,95],
    [113,95, 132,95, 138,157, 156,157],
    [156,157, 171,157, 178,128, 186,128]
  ];
  function sampleMark(index, t, radial) {
    const choice = grain(index, 119);
    const depth = .052*(grain(index, 481) - .5);
    const angle = t*twoPi;
    if (choice < .56) {
      const accent = Math.sin(angle*2) < 0;
      const radius = 1 + radial*(accent ? .039 : .017);
      return [radius*Math.cos(angle), radius*Math.sin(angle), depth, accent ? .95 : .43];
    }
    if (choice < .86) {
      const segment = waveSegments[Math.min(2,Math.floor(t*3))];
      const u = (t*3) % 1;
      const x = bezier(segment[0],segment[2],segment[4],segment[6],u);
      const y = bezier(segment[1],segment[3],segment[5],segment[7],u);
      return [(x-128)/84 + .031*radial, (128-y)/84 + .038*(grain(index,419)*2-1), depth+.035, 1.];
    }
    if (choice < .95) {
      const phi = Math.floor(t*4)*Math.PI/2;
      const radius = .68 + .14*((t*4)%1);
      return [radius*Math.cos(phi) - .016*radial*Math.sin(phi),
              radius*Math.sin(phi) + .016*radial*Math.cos(phi), depth, .65];
    }
    const first = t < .5;
    const radius = Math.sqrt(grain(index,235))*(first ? .070 : .059);
    return [(first ? -15 : 28)/84 + radius*Math.cos(2*angle),
            (first ? 33 : -29)/84 + radius*Math.sin(2*angle), depth+.04, 1.];
  }

  function makeParticles() {
    const data = new Float32Array(pointCount*12);
    // Advance by a coprime stride so quality reductions sample every strand.
    let stride = 137;
    while (pointCount % stride === 0) stride += 2;
    for (let i = 0; i < pointCount; i++) {
      const id = (i*stride) % pointCount;
      const strand = Math.floor(id/samplesPerStrand);
      const g = grain(id, 373), h = grain(id, 727);
      const angular = ((id % samplesPerStrand) + .45*grain(strand,83) + .18*g)/samplesPerStrand;
      const side = 2*strand/(strandCount-1)-1;
      const hairline = Math.abs(side) > .92 ? 1 : 0;
      // The expression-field motif has three offset membranes of tiled grains.
      const row = Math.floor(grain(id,271)*18);
      const col = Math.floor(grain(id,637)*29);
      const layer = Math.floor(grain(id,853)*3);
      const tile = .5+.5*Math.sin(col*.37 + 1.1*Math.cos(row*.51) + layer*.77);
      const mx = (col-14 + (g-.5)*.70)*.063 + (layer-1)*.15;
      const my = (row-8.5 + (h-.5)*.70)*.065 + (layer-1)*.12;
      const mz = (layer-1)*.33 + .03*tile + (grain(id,97)-.5)*.014;
      const mark = sampleMark(id, angular, 2*h-1);
      data.set([angular*twoPi,side + .003*(h-.5),hairline,g,
                mx,my,mz,tile*(.65+.35*h), ...mark], i*12);
    }
    return data;
  }

  function setFallback() {
    stage.classList.remove("orbit-live");
    document.documentElement.classList.add("orbit-static");
    if (frame) cancelAnimationFrame(frame);
    frame = previous = 0;
  }

  function prepareRenderer() {
    gl = canvas.getContext("webgl", {
      alpha: true, antialias: false, depth: false, stencil: false,
      premultipliedAlpha: true, preserveDrawingBuffer: false
    });
    if (!gl) return false;
    const shaders = [];
    program = gl.createProgram();
    if (!program) return false;
    for (const [type, source] of [[gl.VERTEX_SHADER,vertexSource],[gl.FRAGMENT_SHADER,fragmentSource]]) {
      const shader = gl.createShader(type);
      if (!shader) return false;
      gl.shaderSource(shader, source);
      gl.compileShader(shader);
      gl.attachShader(program, shader);
      shaders.push(shader);
    }
    gl.linkProgram(program);
    for (const shader of shaders) gl.deleteShader(shader);
    if (!gl.getProgramParameter(program, gl.LINK_STATUS)) {
      gl.deleteProgram(program);
      program = null;
      return false;
    }
    gl.useProgram(program);
    const buffer = gl.createBuffer();
    if (!buffer) return false;
    gl.bindBuffer(gl.ARRAY_BUFFER, buffer);
    gl.bufferData(gl.ARRAY_BUFFER, makeParticles(), gl.STATIC_DRAW);
    ["aSeed","aMatrix","aMark"].forEach((name,index) => {
      const location = gl.getAttribLocation(program, name);
      gl.enableVertexAttribArray(location);
      gl.vertexAttribPointer(location, 4, gl.FLOAT, false, 48, index*16);
    });
    uniforms = Object.fromEntries(["uTime","uWeights","uClip","uPointer","uDpr","uGrain"]
      .map(name => [name, gl.getUniformLocation(program, name)]));
    gl.enable(gl.BLEND);
    gl.blendFuncSeparate(gl.SRC_ALPHA, gl.ONE, gl.ONE, gl.ONE_MINUS_SRC_ALPHA);
    gl.clearColor(0,0,0,0);
    return true;
  }

  function resize() {
    if (!uniforms || gl.isContextLost()) return;
    const width = Math.max(1, stage.clientWidth), height = Math.max(1, stage.clientHeight);
    dpr = Math.min(window.devicePixelRatio || 1, compact ? 1.5 : 2, quality < .8 ? 1.25 : 2);
    const pixelsX = Math.round(width*dpr), pixelsY = Math.round(height*dpr);
    if (canvas.width !== pixelsX || canvas.height !== pixelsY) {
      canvas.width = pixelsX;
      canvas.height = pixelsY;
    }
    gl.viewport(0, 0, canvas.width, canvas.height);
    const scale = width < 540
      ? Math.min(width/2.72, height/2.06)
      : Math.min(width/2.80, height/2.55);
    gl.uniform2f(uniforms.uClip, 2*scale/width, 2*scale/height);
    gl.uniform1f(uniforms.uDpr, dpr);
    gl.uniform1f(uniforms.uGrain, Math.min(1.42,Math.max(.96,scale/205)));
  }

  function ease(t) { return t*t*t*(t*(6*t-15)+10); }
  function updateControls(index) {
    if (shownPhase !== index) {
      shownPhase = index;
      for (const button of controls) {
        button.setAttribute("aria-pressed", String(Number(button.dataset.orbitPhase) === index));
      }
      if (label) label.textContent = names[index];
    }
    if (toggle && toggle.dataset.paused !== String(paused)) {
      toggle.dataset.paused = String(paused);
      toggle.setAttribute("aria-label", paused ? "Play animation" : "Pause animation");
    }
  }

  function advance(dt) {
    if (transition) {
      transition.elapsed += dt;
      const p = Math.min(1, transition.elapsed / 1.35);
      const amount = ease(p);
      for (let i = 0; i < 4; i++) {
        weights[i] = (1-amount)*transition.from[i] + (i === transition.to ? amount : 0);
      }
      if (p >= 1) transition = null;
      return;
    }
    if (paused) return;
    cycle = (cycle+dt) % (phaseSeconds*4);
    const location = cycle/phaseSeconds, index = Math.floor(location);
    const blend = ease(Math.min(1, Math.max(0,(location-index-.47)/.53)));
    const next = (index+1)%4;
    weights.fill(0);
    weights[index] = 1-blend;
    weights[next] = blend;
    updateControls(blend < .5 ? index : next);
  }

  function requestPaint() {
    if (!frame && !document.hidden && onScreen && !motion.matches && uniforms && !gl.isContextLost()) {
      frame = requestAnimationFrame(render);
    }
  }

  function render(now) {
    frame = 0;
    if (!onScreen || document.hidden || motion.matches || !uniforms) return;
    const elapsed = previous ? (now-previous)/1000 : 0;
    previous = now;
    const dt = Math.min(.085, elapsed);
    if (!paused) time += dt;
    if (elapsed > .044 && elapsed < .20) slowFrames++;
    else slowFrames = Math.max(0,slowFrames-.45);
    if (slowFrames > 55 && quality > .5) {
      quality = Math.max(.5, quality*.73);
      slowFrames = 0;
      resize();
    }
    advance(dt);
    const follow = 1-Math.exp(-dt*5);
    pointer.x += (pointer.targetX-pointer.x)*follow;
    pointer.y += (pointer.targetY-pointer.y)*follow;
    gl.clear(gl.COLOR_BUFFER_BIT);
    gl.uniform1f(uniforms.uTime, time);
    gl.uniform2f(uniforms.uPointer, pointer.x, pointer.y);
    gl.uniform4fv(uniforms.uWeights, weights);
    gl.drawArrays(gl.POINTS, 0, Math.floor(pointCount*quality));
    stage.classList.add("orbit-live");
    document.documentElement.classList.remove("orbit-static");
    if (!paused || transition) requestPaint();
    else previous = 0;
  }

  function resumeIfVisible() {
    previous = 0;
    if (!onScreen || document.hidden) {
      if (frame) cancelAnimationFrame(frame);
      frame = 0;
    } else requestPaint();
  }

  function configureMotion() {
    if (motion.matches) { setFallback(); return; }
    try {
      if (!uniforms && !prepareRenderer()) { setFallback(); return; }
      resize();
      previous = 0;
      requestPaint();
    } catch {
      uniforms = null;
      setFallback();
    }
  }

  for (const button of controls) {
    button.addEventListener("click", () => {
      const index = Number(button.dataset.orbitPhase);
      if (!Number.isInteger(index) || index < 0 || index > 3) return;
      transition = { from: weights.slice(), to: index, elapsed: 0 };
      cycle = index*phaseSeconds;
      paused = true;
      updateControls(index);
      requestPaint();
    });
  }
  toggle?.addEventListener("click", () => {
    paused = !paused;
    updateControls(shownPhase);
    previous = 0;
    requestPaint();
  });
  stage.addEventListener("pointermove", event => {
    if (paused || event.pointerType === "touch") return;
    const rect = stage.getBoundingClientRect();
    pointer.targetX = (event.clientX-rect.left)/rect.width*2-1;
    pointer.targetY = 1-(event.clientY-rect.top)/rect.height*2;
  }, { passive: true });
  stage.addEventListener("pointerleave", () => { pointer.targetX = pointer.targetY = 0; });
  canvas.addEventListener("webglcontextlost", event => {
    event.preventDefault();
    uniforms = null;
    setFallback();
  });
  canvas.addEventListener("webglcontextrestored", configureMotion);
  if ("ResizeObserver" in window) {
    new ResizeObserver(() => { resize(); requestPaint(); }).observe(stage);
  } else window.addEventListener("resize", () => { resize(); requestPaint(); });
  if ("IntersectionObserver" in window) {
    new IntersectionObserver(([entry]) => {
      onScreen = entry.isIntersecting;
      resumeIfVisible();
    }).observe(stage);
  }
  document.addEventListener("visibilitychange", resumeIfVisible);
  motion.addEventListener("change", configureMotion);
  updateControls(0);
  configureMotion();
})();
