/* Entry 187: the HEALPix pixel (RING order) that holds a direction.
   Written from the published geometry (Gorski et al. 2005, ApJ 622, 759, Section 5), not from any HEALPix source code.  In the flat
   map of the sphere every pixel is a diamond, so the pixel that holds a point is the one whose centre is nearest when distances
   are measured along the diamond's two diagonals.  Only the two rings on either side of the point can hold it.
   Rings are counted from the nearer pole in the caps and from the north pole in between; ring i of a cap holds 4 i pixels and
   every ring between the caps 4 nside.  Checked against healpy; see README.md.                                              */
function ang2pixRing(nside, z, phi) {          // z = cos(theta), phi in radians
  const turn = phi / (2 * Math.PI), quarter = 4 * (turn - Math.floor(turn));   // longitude in quarter turns, 0 to 4
  const capPixels = 2 * nside * (nside - 1);                                   // pixels in the rings before ring nside
  let best = Infinity, pixel = -1;
  if (Math.abs(z) > 2 / 3) {                                                   // polar caps
    const face = Math.min(3, Math.floor(quarter)), across = quarter - face;    // which quarter, and how far across it
    const height = nside * Math.sqrt(3 * (1 - Math.abs(z)));                   // ring number as a continuous coordinate
    const below = Math.floor(height);
    for (const ring of [below, below + 1]) {
      if (ring < 1 || ring > nside) continue;
      const x = (across - 0.5) * height;                                       // distance from the middle of the quarter, in pixels
      const k = Math.max(0, Math.min(ring - 1, Math.round(x + (ring - 1) / 2)));
      const distance = Math.abs(x - (k - (ring - 1) / 2)) + Math.abs(height - ring) / 2;
      if (distance >= best) continue;
      best = distance;
      const inRing = face * ring + k;
      pixel = z > 0 ? 2 * ring * (ring - 1) + inRing : 12 * nside * nside - 2 * ring * (ring + 1) + inRing;
    }
    return pixel;
  }
  const x = nside * quarter, height = nside * (2 - 1.5 * z);                   // equatorial belt: ring number is linear in z
  const below = Math.floor(height);
  for (const ring of [below, below + 1]) {
    if (ring < nside || ring > 3 * nside) continue;
    const shift = (ring - nside) % 2 === 0 ? 0.5 : 0;                          // every other ring starts half a pixel along
    const k = Math.round(x - shift);
    const distance = Math.abs(x - shift - k) + Math.abs(height - ring) / 2;
    if (distance >= best) continue;
    best = distance;
    pixel = capPixels + (ring - nside) * 4 * nside + ((k % (4 * nside)) + 4 * nside) % (4 * nside);
  }
  return pixel;
}
if (typeof module !== 'undefined') module.exports = { ang2pixRing };
