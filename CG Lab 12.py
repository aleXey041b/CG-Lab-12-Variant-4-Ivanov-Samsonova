import tkinter as tk
from tkinter import ttk, messagebox, filedialog
from collections import defaultdict
from math import isfinite, radians, sin, cos

WIDTH, HEIGHT = 410, 340
BEZIER, DU_SABIN = "Поверхность Безье", "Поверхность Ду-Сабина"
GRAY, BLUE, ORANGE = (150, 150, 150), (20, 105, 184), (184, 96, 42)


def interpolate(a, b, t):
    return tuple((1 - t) * x + t * y for x, y in zip(a, b))


def mean(points):
    return tuple(sum(axis) / len(points) for axis in zip(*points))


def de_casteljau(points, t):
    while len(points) > 1:
        points = [interpolate(a, b, t) for a, b in zip(points, points[1:])]
    return points[0]


def bezier_point(grid, u, v):
    return de_casteljau([de_casteljau(row, u) for row in grid], v)


def grid_faces(rows, cols):
    return [(i*cols+j, i*cols+j+1, (i+1)*cols+j+1, (i+1)*cols+j)
            for i in range(rows-1) for j in range(cols-1)]


def parameters(t, level):
    values = [0.0, 1.0]
    for _ in range(level):
        values = [x for a, b in zip(values, values[1:])
                  for x in (a, a + t*(b-a))] + [1.0]
    return values


def bezier_mesh(points, cols, t, level):
    grid = [points[i:i+cols] for i in range(0, len(points), cols)]
    values = parameters(t, level)
    vertices = [bezier_point(grid, u, v) for v in values for u in values]
    return vertices, grid_faces(len(values), len(values))


def topology(points, faces):
    edges, incident = defaultdict(list), defaultdict(list)
    for fi, face in enumerate(faces):
        if len(face) < 3 or len(set(face)) != len(face):
            raise ValueError("Грань должна содержать не менее трех разных вершин.")
        for i, a in enumerate(face):
            b = face[(i+1) % len(face)]
            if not 0 <= a < len(points) or not 0 <= b < len(points):
                raise ValueError("Номер вершины вне диапазона.")
            edges[tuple(sorted((a, b)))].append(fi)
            incident[a].append(fi)
    if len(incident) != len(points) or any(len(f) != 2 for f in edges.values()):
        raise ValueError("Нужна замкнутая сетка: каждое ребро принадлежит двум граням.")
    rings = {}
    neighbors = defaultdict(lambda: defaultdict(list))
    for (a, b), (f, g) in edges.items():
        for v in (a, b):
            neighbors[v][f].append(g)
            neighbors[v][g].append(f)
    for v, fs in incident.items():
        if len(fs) < 3 or any(len(set(neighbors[v][f])) != 2 for f in fs):
            raise ValueError("Грани вокруг вершины должны образовывать кольцо.")
        ring = [fs[0]]
        while len(ring) < len(fs):
            next_faces = [f for f in neighbors[v][ring[-1]] if f not in ring]
            if not next_faces:
                raise ValueError("Некорректная топология сетки.")
            ring.append(next_faces[0])
        if ring[0] not in neighbors[v][ring[-1]]:
            raise ValueError("Незамкнутое кольцо граней.")
        rings[v] = ring
    return edges, rings


def du_sabin(points, faces):
    edges, rings = topology(points, faces)
    vertices, corners, new_faces = [], {}, []
    for fi, face in enumerate(faces):
        center = mean([points[v] for v in face])
        polygon = []
        for i, v in enumerate(face):
            p = points[v]
            a = interpolate(p, points[face[i-1]], 0.5)
            b = interpolate(p, points[face[(i+1) % len(face)]], 0.5)
            corners[fi, v] = len(vertices)
            polygon.append(len(vertices))
            vertices.append(mean([p, a, b, center]))
        new_faces.append(tuple(polygon))
    for (a, b), (f, g) in edges.items():
        new_faces.append((corners[f, a], corners[f, b], corners[g, b], corners[g, a]))
    for v, ring in rings.items():
        new_faces.append(tuple(corners[f, v] for f in ring))
    return vertices, new_faces


def project(p, angle=35):
    x, y, z = p
    a, b = radians(angle), radians(24)
    horizontal = x*cos(a) - y*sin(a)
    depth = x*sin(a) + y*cos(a)
    return horizontal, depth*sin(b) - z*cos(b)


def mapping(points, angle):
    xs, ys = zip(*(project(p, angle) for p in points))
    sx, sy = max(xs)-min(xs), max(ys)-min(ys)
    scale = min((WIDTH-40)/max(sx, 1e-9), (HEIGHT-40)/max(sy, 1e-9))
    cx, cy = (max(xs)+min(xs))/2, (max(ys)+min(ys))/2

    def convert(p):
        x, y = project(p, angle)
        return round(WIDTH/2+(x-cx)*scale), round(HEIGHT/2+(y-cy)*scale)
    return convert


class Raster:
    def __init__(self):
        self.data = bytearray([255]) * (WIDTH * HEIGHT * 3)

    def pixel(self, x, y, color):
        if 0 <= x < WIDTH and 0 <= y < HEIGHT:
            i = (y*WIDTH+x)*3
            self.data[i:i+3] = bytes(color)

    def line(self, a, b, color):
        x, y = a
        x2, y2 = b
        dx, dy = abs(x2-x), -abs(y2-y)
        sx, sy = (1 if x < x2 else -1), (1 if y < y2 else -1)
        error = dx+dy
        while True:
            self.pixel(x, y, color)
            if (x, y) == (x2, y2):
                break
            e = 2*error
            if e >= dy:
                error += dy
                x += sx
            if e <= dx:
                error += dx
                y += sy

    def mesh(self, mesh, convert, color, show_vertices):
        points, faces = mesh
        pixels = [convert(p) for p in points]
        edges = {tuple(sorted((a, f[(i+1) % len(f)])))
                 for f in faces for i, a in enumerate(f)}
        for a, b in edges:
            self.line(pixels[a], pixels[b], color)
        if show_vertices:
            for x, y in pixels:
                for dx, dy in ((0, 0), (1, 0), (-1, 0), (0, 1), (0, -1)):
                    self.pixel(x+dx, y+dy, color if color == GRAY else ORANGE)

    def ppm(self):
        return f"P6\n{WIDTH} {HEIGHT}\n255\n".encode() + self.data


def render(source, current, original=True, refined=True, angle=35):
    convert = mapping(source[0], angle)
    left, right = Raster(), Raster()
    left.mesh(source, convert, GRAY, original)
    if original:
        right.mesh(source, convert, GRAY, True)
    right.mesh(current, convert, BLUE, refined)
    return left, right


class CGLab12:
    def __init__(self, root):
        root.title("Построение поверхностей")
        root.resizable(False, False)
        bar = ttk.Frame(root, padding=8)
        bar.pack(fill=tk.X)
        self.method = ttk.Combobox(bar, state="readonly", width=25,
                                   values=(BEZIER, DU_SABIN))
        self.method.current(0)
        self.method.pack(side=tk.LEFT, padx=(0, 8))
        self.entries = {}
        for label, key, value in (("t", "t", "0.5"), ("Столбцов", "cols", "3"),
                                  ("Разбиений", "count", "3"), ("Угол", "angle", "35")):
            ttk.Label(bar, text=label).pack(side=tk.LEFT)
            entry = ttk.Entry(bar, width=5)
            entry.insert(0, value)
            entry.pack(side=tk.LEFT, padx=(3, 8))
            self.entries[key] = entry
        ttk.Button(bar, text="Построить", command=self.build).pack(side=tk.LEFT, padx=4)
        editors = ttk.Frame(root, padding=(8, 0, 8, 6))
        editors.pack(fill=tk.X)
        self.editors = []
        for title in ("Вершины: x y z (по одной на строку)",
                      "Грани: номера вершин с 1 (для Ду-Сабина)"):
            panel = ttk.LabelFrame(editors, text=title, padding=4)
            panel.pack(side=tk.LEFT, fill=tk.BOTH, expand=True, padx=4)
            editor = tk.Text(panel, height=8, width=42)
            editor.pack(fill=tk.BOTH, expand=True)
            self.editors.append(editor)
        self.original = tk.BooleanVar(value=True)
        self.refined = tk.BooleanVar(value=True)
        controls = ttk.Frame(root, padding=(8, 0, 8, 6))
        controls.pack(fill=tk.X)
        for label, variable in (("Исходный полигон", self.original),
                                ("Уточненные вершины", self.refined)):
            ttk.Checkbutton(controls, text=label, variable=variable,
                            command=self.draw).pack(side=tk.LEFT, padx=4)
        for label, command in (("Назад", lambda: self.move(-1)),
                               ("Шаг", lambda: self.move(1)),
                               ("Сохранить растр", self.save)):
            ttk.Button(controls, text=label, command=command).pack(side=tk.LEFT, padx=3)
        panels = ttk.Frame(root, padding=6)
        panels.pack()
        self.canvases = []
        for label in ("Исходная сетка", "Результат построения"):
            panel = ttk.LabelFrame(panels, text=label, padding=4)
            panel.pack(side=tk.LEFT, padx=4)
            canvas = tk.Canvas(panel, width=WIDTH, height=HEIGHT, bg="white",
                               highlightthickness=0)
            canvas.pack()
            self.canvases.append(canvas)
        self.status = ttk.Label(root, padding=5)
        self.status.pack(anchor="w")
        self.details = tk.Text(root, height=5, width=90)
        self.details.pack(fill=tk.X, padx=10, pady=(0, 8))
        self.steps = []
        self.level = self.limit = 0
        self.method.bind("<<ComboboxSelected>>", self.method_changed)
        self.method_changed()

    def method_changed(self, event=None):
        bezier = self.method.get() == BEZIER
        for key in ("t", "cols"):
            self.entries[key].configure(state="normal" if bezier else "disabled")
        self.editors[1].configure(state="disabled" if bezier else "normal")
        self.steps = []
        self.level = self.limit = 0
        for canvas in self.canvases:
            canvas.delete("all")
        self.status.configure(text="")
        self.details.delete("1.0", "end")

    def build(self):
        try:
            rows = self.editors[0].get("1.0", "end").splitlines()
            points = [tuple(map(float, s.split())) for s in rows if s.strip()]
            if not points or any(len(p) != 3 or not all(map(isfinite, p)) for p in points):
                raise ValueError("Введите координаты x y z через пробел.")
            count = int(self.entries["count"].get())
            angle = float(self.entries["angle"].get())
            if not 0 <= count <= 5 or not isfinite(angle):
                raise ValueError("Выберите от 0 до 5 разбиений и числовой угол.")
            method = self.method.get()
            if method == BEZIER:
                cols = int(self.entries["cols"].get())
                t = float(self.entries["t"].get())
                if cols < 2 or len(points) % cols or len(points)//cols < 2 or not 0 < t < 1:
                    raise ValueError("Нужна прямоугольная сетка от 2×2 и 0 < t < 1.")
                source = points, grid_faces(len(points)//cols, cols)
                steps = [bezier_mesh(points, cols, t, k) for k in range(count+1)]
            else:
                rows = self.editors[1].get("1.0", "end").splitlines()
                faces = [tuple(int(v)-1 for v in s.split()) for s in rows if s.strip()]
                topology(points, faces)
                source = points, faces
                steps = [source]
                for _ in range(count):
                    steps.append(du_sabin(*steps[-1]))
            self.source, self.steps, self.angle = source, steps, angle
            self.limit, self.level = count, 0
            self.draw()
        except ValueError as exc:
            messagebox.showerror("Данные", str(exc))

    def move(self, delta):
        if self.steps:
            self.level = max(0, min(self.limit, self.level+delta))
            self.draw()

    def draw(self):
        if not self.steps:
            return
        current = self.steps[self.level]
        rasters = render(self.source, current, self.original.get(),
                         self.refined.get(), self.angle)
        self.images = [tk.PhotoImage(data=r.ppm(), format="PPM") for r in rasters]
        for canvas, image in zip(self.canvases, self.images):
            canvas.delete("all")
            canvas.create_image(0, 0, image=image, anchor=tk.NW)
        points, faces = current
        self.status.configure(text=f"Шаг {self.level} из {self.limit}. "
                                   f"Вершин: {len(points)}. Граней: {len(faces)}.")
        self.details.delete("1.0", "end")
        self.details.insert("end", "Координаты вершин первой грани:\n")
        for v in faces[0]:
            coords = " ".join(f"{x:.4f}" for x in points[v])
            self.details.insert("end", f"{v+1}: {coords}\n")

    def save(self):
        if self.steps:
            path = filedialog.asksaveasfilename(defaultextension=".png",
                                                filetypes=[("PNG", "*.png")])
            if path:
                self.images[-1].write(path, format="png")


if __name__ == "__main__":
    root = tk.Tk()
    CGLab12(root)
    root.mainloop()
