// projection.js - the picture on the home page.
//
// Two equations in two unknowns are two straight lines; the solution is where they cross.
//   Kaczmarz: project on line 1, then line 2, then line 1 again...  (it forgets earlier equations)
//   Huang (an ABS method): project on line 1, then move ALONG line 1 until line 2 is met.
// The solution is the origin, line 1 is horizontal, line 2 makes the chosen angle with it.
{
  const svg = document.getElementById('projection');
  const angle = document.getElementById('angle');
  const out = document.getElementById('steps');
  const W = 560, H = 400, O = [120, 300];           // O = pixel position of the solution
  const start = [330, 235];                         // starting point, in units with y upwards
  const px = p => [O[0] + p[0], O[1] - p[1]].map(v => v.toFixed(1)).join(',');

  function draw() {
    const t = angle.value * Math.PI / 180;
    const d1 = [1, 0], d2 = [Math.cos(t), Math.sin(t)];           // directions of the two lines
    const project = (p, d) => { const k = p[0] * d[0] + p[1] * d[1]; return [k * d[0], k * d[1]]; };

    // Kaczmarz: count projections until the distance to the solution is 1% of the initial one.
    const zigzag = [start];
    const goal = Math.hypot(...start) / 100;
    let p = start;
    while (Math.hypot(...p) > goal && zigzag.length < 5000) {
      p = project(p, zigzag.length % 2 ? d1 : d2);
      zigzag.push(p);
    }
    // Huang: first the same projection on line 1, then straight to the crossing point.
    const huang = [start, project(start, d1), [0, 0]];

    const line = d => { const far = 900; return `<line x1="${O[0] - far * d[0]}" y1="${O[1] + far * d[1]}" x2="${O[0] + far * d[0]}" y2="${O[1] - far * d[1]}" stroke="#fff" stroke-width="2"/>`; };
    const path = (pts, colour, width) => `<polyline points="${pts.map(px).join(' ')}" fill="none" stroke="${colour}" stroke-width="${width}" stroke-linejoin="round"/>`;
    const dot = (q, colour, r) => { const [x, y] = px(q).split(','); return `<circle cx="${x}" cy="${y}" r="${r}" fill="${colour}"/>`; };
    const text = (x, y, s, anchor = 'start') => `<text x="${x}" y="${y}" fill="#fff" font-size="17" text-anchor="${anchor}">${s}</text>`;
    // The label of line 2 is written along the line, just above it.
    const label2 = `<text transform="translate(${O}) rotate(${-angle.value})" x="95" y="-14" fill="#fff" font-size="17">equation 2</text>`;

    svg.innerHTML = line(d1) + line(d2) + path(huang, '#ffd42e', 7) + path(zigzag, '#ff9d85', 2.5) +
      dot(start, '#fff', 7) + dot([0, 0], '#ffd42e', 9) +
      text(W - 14, O[1] + 26, 'equation 1', 'end') +
      label2 +
      text(O[0] + start[0] + 12, O[1] - start[1] + 5, 'start') +
      text(O[0] + 6, O[1] + 30, 'solution');
    out.textContent = `At ${angle.value}°, Huang needs 2 steps. Kaczmarz needs ${zigzag.length - 1} to get within 1% of the initial distance.`;
  }
  angle.addEventListener('input', draw);
  draw();
}
