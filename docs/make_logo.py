"""Generate the astrolinedata logo (SVG): a stick spectrum of a ro-vibrational band."""

import math
import sys
from pathlib import Path


def band_lines(n_j: int = 21, b_over_kt: float = 0.016) -> list[tuple[float, float]]:
    """(position, height) of P- and R-branch lines; position in [-1, 1], height in [0, 1].

    Heights: (2J+1) exp(-B J(J+1)/kT). R branch: spacing shrinks (band head side),
    P branch: spacing grows, as for a molecule with B' < B''.
    """
    lines = []
    for j in range(n_j):
        h = (2 * j + 1) * math.exp(-b_over_kt * j * (j + 1))
        m_r, m_p = j + 1, -j  # R(J): m = J+1, P(J): m = -J (P(0) does not exist)
        lines.append((0.075 * m_r - 0.0006 * m_r**2, h))
        if j > 0:
            lines.append((0.075 * m_p - 0.0006 * m_p**2, h * 0.92))
    hmax = max(h for _, h in lines)
    xmin, xmax = min(x for x, _ in lines), max(x for x, _ in lines)
    mid, half = (xmin + xmax) / 2, (xmax - xmin) / 2
    return [((x - mid) / half, h / hmax) for x, h in lines]


def icon_group(x0: float, y0: float, size: float, rid: str) -> str:
    """The square icon at (x0, y0) with edge length size."""
    s = size / 512
    r = 104 * s
    bars = []
    left, right, base, top = x0 + 74 * s, x0 + 438 * s, y0 + 396 * s, y0 + 150 * s
    for x, h in band_lines():
        px = left + (x + 1) / 2 * (right - left)
        py = base - h * (base - top)
        bars.append(f'<line x1="{px:.1f}" y1="{base:.1f}" x2="{px:.1f}" y2="{py:.1f}"/>')
    stars = [(214, 70, 2.2), (402, 82, 2.6), (318, 116, 1.8), (452, 150, 2.0), (66, 214, 1.5), (250, 132, 1.4)]
    star_svg = "".join(f'<circle cx="{x0 + x * s:.1f}" cy="{y0 + y * s:.1f}" r="{rad * s:.1f}"/>' for x, y, rad in stars)
    return f'''
  <defs>
    <linearGradient id="{rid}-sky" x1="0" y1="0" x2="0" y2="1">
      <stop offset="0" stop-color="#0b1633"/>
      <stop offset="1" stop-color="#1d3566"/>
    </linearGradient>
    <linearGradient id="{rid}-lines" gradientUnits="userSpaceOnUse" x1="{left:.1f}" y1="0" x2="{right:.1f}" y2="0">
      <stop offset="0" stop-color="#5ec8ff"/>
      <stop offset="0.5" stop-color="#f4f1e8"/>
      <stop offset="1" stop-color="#ffa24c"/>
    </linearGradient>
    <radialGradient id="{rid}-glow" cx="0.5" cy="0.5" r="0.5">
      <stop offset="0" stop-color="#fff6d8" stop-opacity="1"/>
      <stop offset="0.35" stop-color="#ffd27a" stop-opacity="0.55"/>
      <stop offset="1" stop-color="#ffd27a" stop-opacity="0"/>
    </radialGradient>
  </defs>
  <rect x="{x0:.1f}" y="{y0:.1f}" width="{size:.1f}" height="{size:.1f}" rx="{r:.1f}" fill="url(#{rid}-sky)"/>
  <g fill="#ffffff" opacity="0.75">{star_svg}</g>
  <circle cx="{x0 + 116 * s:.1f}" cy="{y0 + 112 * s:.1f}" r="{54 * s:.1f}" fill="url(#{rid}-glow)"/>
  <circle cx="{x0 + 116 * s:.1f}" cy="{y0 + 112 * s:.1f}" r="{8 * s:.1f}" fill="#fffbea"/>
  <g stroke="url(#{rid}-lines)" stroke-width="{6.0 * s:.2f}" stroke-linecap="round">{"".join(bars)}</g>
  <line x1="{x0 + 52 * s:.1f}" y1="{base + 14 * s:.1f}" x2="{x0 + 460 * s:.1f}" y2="{base + 14 * s:.1f}"
        stroke="#9fb3d9" stroke-width="{3 * s:.2f}" stroke-linecap="round" opacity="0.8"/>
'''


def icon_svg(size: int = 512) -> str:
    """The square icon alone."""
    return (f'<svg xmlns="http://www.w3.org/2000/svg" width="{size}" height="{size}" viewBox="0 0 {size} {size}">'
            f'<title>astrolinedata</title>{icon_group(0, 0, size, "i")}</svg>\n')


TAGLINE = "FETCH · CONVERT · MANAGE LINE DATA"


def logo_svg(dark: bool = False, tagline: str = TAGLINE) -> str:
    """Icon plus the word mark and tagline; dark=True for dark backgrounds."""
    ink, accent = ("#f2f5fb", "#ffb15e") if dark else ("#1d3566", "#e07b1f")
    font = "font-family=\"'Source Sans 3','Source Sans Pro','Segoe UI','Helvetica Neue',Arial,'DejaVu Sans',sans-serif\""
    return f'''<svg xmlns="http://www.w3.org/2000/svg" width="1240" height="300" viewBox="0 0 1240 300">
  <title>astrolinedata</title>{icon_group(20, 20, 260, "w")}
  <text x="318" y="182" {font} font-size="118" letter-spacing="-1" fill="{ink}"><tspan font-weight="300">astro</tspan><tspan font-weight="700" fill="{accent}">line</tspan><tspan font-weight="300">data</tspan></text>
  <text x="322" y="246" {font} font-size="34" letter-spacing="2" fill="{ink}" opacity="0.7">{tagline}</text>
</svg>
'''



def social_svg(tagline: str = TAGLINE) -> str:
    """GitHub social preview (1280 x 640): word mark, tagline and a wide band spectrum."""
    width, height = 1280, 640
    font = "font-family=\"'Source Sans 3','Source Sans Pro','Segoe UI','Helvetica Neue',Inter,Arial,'DejaVu Sans',sans-serif\""
    left, right, base, top = 130.0, 1150.0, 556.0, 330.0
    bars = []
    for x, h in band_lines():
        px = left + (x + 1) / 2 * (right - left)
        py = base - h * (base - top)
        bars.append(f'<line x1="{px:.1f}" y1="{base:.1f}" x2="{px:.1f}" y2="{py:.1f}"/>')
    stars = [(96, 70, 2.0), (300, 46, 1.6), (520, 92, 1.4), (760, 40, 2.2), (980, 84, 1.6), (1190, 56, 2.4),
             (1222, 210, 1.5), (60, 300, 1.6), (1236, 360, 1.3), (420, 150, 1.2), (870, 132, 1.3)]
    star_svg = "".join(f'<circle cx="{x}" cy="{y}" r="{r}"/>' for x, y, r in stars)
    return f'''<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">
  <title>astrolinedata</title>
  <defs>
    <linearGradient id="s-sky" x1="0" y1="0" x2="0" y2="1">
      <stop offset="0" stop-color="#0b1633"/>
      <stop offset="1" stop-color="#1d3566"/>
    </linearGradient>
    <linearGradient id="s-lines" gradientUnits="userSpaceOnUse" x1="{left}" y1="0" x2="{right}" y2="0">
      <stop offset="0" stop-color="#5ec8ff"/>
      <stop offset="0.5" stop-color="#f4f1e8"/>
      <stop offset="1" stop-color="#ffa24c"/>
    </linearGradient>
    <radialGradient id="s-glow" cx="0.5" cy="0.5" r="0.5">
      <stop offset="0" stop-color="#fff6d8" stop-opacity="1"/>
      <stop offset="0.35" stop-color="#ffd27a" stop-opacity="0.55"/>
      <stop offset="1" stop-color="#ffd27a" stop-opacity="0"/>
    </radialGradient>
  </defs>
  <rect width="{width}" height="{height}" fill="url(#s-sky)"/>
  <g fill="#ffffff" opacity="0.7">{star_svg}</g>
  <circle cx="124" cy="92" r="80" fill="url(#s-glow)"/>
  <circle cx="124" cy="92" r="11" fill="#fffbea"/>
  <text x="{width / 2}" y="200" text-anchor="middle" {font} font-size="132" letter-spacing="-1" fill="#f2f5fb"><tspan font-weight="300">astro</tspan><tspan font-weight="700" fill="#ffb15e">line</tspan><tspan font-weight="300">data</tspan></text>
  <text x="{width / 2}" y="264" text-anchor="middle" {font} font-size="34" letter-spacing="2" fill="#f2f5fb" opacity="0.75">{tagline}</text>
  <g stroke="url(#s-lines)" stroke-width="8" stroke-linecap="round">{"".join(bars)}</g>
  <line x1="100" y1="{base + 16}" x2="1180" y2="{base + 16}" stroke="#9fb3d9" stroke-width="3" stroke-linecap="round" opacity="0.8"/>
</svg>
'''


if __name__ == "__main__":
    out = Path(sys.argv[1] if len(sys.argv) > 1 else ".")
    out.mkdir(parents=True, exist_ok=True)
    (out / "astrolinedata-icon.svg").write_text(icon_svg())
    (out / "astrolinedata-logo.svg").write_text(logo_svg())
    (out / "astrolinedata-logo-dark.svg").write_text(logo_svg(dark=True))
    (out / "astrolinedata-social.svg").write_text(social_svg())
