"""二維剖面圖（SVG）：設計導槽、凸輪、連桿時快速目視用。

    s = Svg(x0, x1, y0, y1, width=1200); s.poly(pts, "#c33"); s.save("a.svg")
轉成 PNG：qlmanage -t -s 1400 -o <目錄> a.svg
"""


class Svg:
    def __init__(self, x0, x1, y0, y1, width=1200, grid=1.0):
        self.x0, self.y1, self.k = x0, y1, width / (x1 - x0)
        self.w, self.h = width, (y1 - y0) * self.k
        self.e = []
        if grid:
            x = int(x0 / grid) * grid
            while x <= x1:
                self.line([(x, y0), (x, y1)], "#ddd", .6)
                self.text(x, y0 + 4 / self.k, f"{x:g}", 10, "#888")
                x += grid
            y = int(y0 / grid) * grid
            while y <= y1:
                self.line([(x0, y), (x1, y)], "#ddd", .6)
                self.text(x0 + 2 / self.k, y, f"{y:g}", 10, "#888")
                y += grid

    def _p(self, pts):
        return " ".join(f"{(x - self.x0) * self.k:.2f},{(self.y1 - y) * self.k:.2f}" for x, y in pts)

    def line(self, pts, c="#000", w=1.2):
        self.e.append(f'<polyline points="{self._p(pts)}" fill="none" stroke="{c}" stroke-width="{w}"/>')

    def poly(self, pts, c="#000", w=1.0, fill="none", op=0.3):
        self.e.append(f'<polygon points="{self._p(pts)}" fill="{fill}" fill-opacity="{op}" stroke="{c}" stroke-width="{w}"/>')

    def circle(self, x, y, r, c="#000", w=1.0):
        self.e.append(f'<circle cx="{(x - self.x0) * self.k:.2f}" cy="{(self.y1 - y) * self.k:.2f}" r="{r * self.k:.2f}" '
                      f'fill="none" stroke="{c}" stroke-width="{w}"/>')

    def text(self, x, y, s, size=12, c="#000"):
        self.e.append(f'<text x="{(x - self.x0) * self.k:.1f}" y="{(self.y1 - y) * self.k:.1f}" font-size="{size}" '
                      f'font-family="Helvetica" fill="{c}">{s}</text>')

    def save(self, path):
        with open(path, "w", encoding="utf-8") as f:
            f.write(f'<svg xmlns="http://www.w3.org/2000/svg" width="{self.w:.0f}" height="{self.h:.0f}" '
                    f'viewBox="0 0 {self.w:.0f} {self.h:.0f}"><rect width="100%" height="100%" fill="#fff"/>'
                    + "".join(self.e) + "</svg>")
