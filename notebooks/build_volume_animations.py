"""Render the two ECCOv4r4 overlap examples. Requires Julia and Pillow."""
import argparse
import csv
from datetime import date, timedelta
from functools import lru_cache
import json
from pathlib import Path
import subprocess
import tempfile

from PIL import Image, ImageDraw, ImageFont, ImageColor

HERE = Path(__file__).resolve().parent
SCALE = 2
WIDTH, HEIGHT = 1600, 878
INK = "#151c24"
GRID = "#c8d1dc"
BLUE = "#395b9a"
TRACKS = ["#14756e", "#d06032", "#71569f"]
CASES = {
    "dateline": dict(stem="16_dateline_overlap", x=(175.5, 184.5), y=(-62.8, -58.7),
                     z=(0, 185), ticks=([176,178,180,182,184], [-62,-61,-60,-59], [0,40,80,120,160]),
                     seam=180, days=14, total=8804),
    "llc": dict(stem="17_llc_overlap", x=(-39.6, -23.4), y=(24.8, 35.2),
                z=(660, 1280), ticks=([-38,-35,-32,-29,-26], [26,28,30,32,34], [700,850,1000,1150]),
                seam=-38, days=22, total=2807),
}


@lru_cache(None)
def font(size, bold):
    for path, index in [
        ("/System/Library/Fonts/Helvetica.ttc", int(bold)),
        ("arialbd.ttf" if bold else "arial.ttf", 0),
        ("DejaVuSans-Bold.ttf" if bold else "DejaVuSans.ttf", 0),
    ]:
        try:
            return ImageFont.truetype(path, size * SCALE, index=index)
        except OSError:
            continue
    return ImageFont.load_default(size=size * SCALE)


def scale(p):
    return tuple(round(v*SCALE) for v in p)


def text(draw, x, y, label, size=21, bold=False, anchor="mm"):
    draw.text(scale((x, y)), label, fill=INK, font=font(size, bold), anchor=anchor)


def line(draw, pts, color=INK, weight=2.6):
    draw.line([scale(p) for p in pts], fill=color, width=round(SCALE*weight), joint="curve")


def project(x, y, z, offset):
    # Normalized coordinates of an oblique view. North recedes and depth increases downward.
    return offset + 85 + 520*x + 124*y, 244 + 73*x - 150*y + 507*z


def degree(v, lon):
    if v == 180:
        return "180°"
    if lon:
        return f"{v}°E" if 0 < v < 180 else f"{360-v if v>180 else -v}°W"
    return f"{abs(v)}°{'N' if v>0 else 'S'}"


def norm(v, bounds):
    return (v-bounds[0]) / (bounds[1]-bounds[0])


def axes(draw, case, offset):
    p = lambda x,y,z: project(x,y,z,offset)
    xt, yt, zt = case["ticks"]
    for val in xt:
        x = norm(val, case["x"])
        line(draw, [p(x,0,1), p(x,1,1), p(x,1,0)], GRID, 1)
        u,v = p(x,0,1)
        line(draw, [(u,v), (u-5,v+6)])
        text(draw,u-7,v+25,degree(val,True))
    for val in yt:
        y = norm(val, case["y"])
        line(draw, [p(0,y,0), p(0,y,1), p(1,y,1)], GRID, 1)
        u,v = p(1,y,1)
        line(draw, [(u,v), (u+6,v+1)])
        text(draw,u+12,v+3,degree(val,False),anchor="lm")
    for val in zt:
        z = .42 + .58*norm(val, case["z"])
        line(draw,[p(0,0,z),p(0,1,z),p(1,1,z)],GRID,1)
        u,v = p(0,0,z)
        line(draw,[(u-6,v),(u,v)])
        text(draw,u-12,v,str(val),anchor="rm")
    for x in (0,1):
        for y in (0,1):
            line(draw, [p(x,y,0), p(x,y,1)])
    for z in (0,1):
        ring = [p(x,y,z) for x,y in [(0,0),(1,0),(1,1),(0,1),(0,0)]]
        if z == 0:
            draw.polygon([scale(v) for v in ring], fill="#f4f7fb")
        line(draw,ring)
    text(draw,offset+42,318,"Depth",20,True)
    text(draw,offset+42,343,"(m)",20)


@lru_cache(None)
def shade(color, fraction):
    return tuple(round(x*fraction) for x in ImageColor.getrgb(color))


def mark(draw, x, y, color, dx, dy, height):
    # Each glyph marks one occupied center. Its thickness is for visibility only.
    corners = [scale((x+520*a*dx+124*b*dy,y+73*a*dx-150*b*dy))
               for a,b in [(-1,-1),(1,-1),(1,1),(-1,1)]]
    if height:
        lower = [(u, v+height*SCALE) for u,v in corners]
        for i, factor in enumerate((.86, .66)):
            draw.polygon([corners[i], corners[i+1], lower[i+1], lower[i]], fill=shade(color,factor))
    draw.polygon(corners, fill=color)


def frame(case, when, rows):
    image = Image.new("RGB", (WIDTH*SCALE,HEIGHT*SCALE), "white")
    d = ImageDraw.Draw(image)
    text(d,400,44,"Direct connectivity",34,True)
    text(d,1200,44,"Daily volume overlap",34,True)
    text(d,800,44,when.strftime("%d %b %Y"),30,True)
    regular = case["seam"] == 180
    dx = .44*(.5 if regular else 1)/(case["x"][1]-case["x"][0])
    dy = .44*(.5 if regular else .84)/(case["y"][1]-case["y"][0])
    columns = {}
    points = []
    for row in rows:
        x,y,z = (norm(float(row[k]),case[k]) for k in ("x","y","z"))
        rank = int(row["rank"])-1
        col = row["column"]
        if col not in columns or z < columns[col][2]:
            columns[col] = (x,y,z,rank)
        points.append((x,y,z,rank))
    # Draw distant centers before near ones. Both panels use the very same coordinates.
    points.sort(key=lambda q: (q[1],q[2],-q[0]),reverse=True)
    for offset in (0,800):
        axes(d,case,offset)
        for x,y,z,rank in points:
            u,v = project(x,y,.42 + .58*z,offset)
            mark(d,u,v-(6 if regular else 11),TRACKS[rank] if offset else BLUE,
                 dx,dy,12 if regular else 22)
        for x,y,_,rank in columns.values():
            mark(d,*project(x,y,0,offset),TRACKS[rank] if offset else BLUE,dx,dy,0)
        seam = norm(case["seam"],case["x"])
        for step in range(12):
            dash = [project(seam, (step+t)/12, 0, offset) for t in (0,.58)]
            line(d,dash,"white",5)
            line(d,dash,INK,2.6)
    return image.resize((WIDTH,HEIGHT), Image.Resampling.LANCZOS)


def render(folder, name):
    case = CASES[name]
    days = {}
    with (folder / (name+".csv")).open() as source:
        for row in csv.DictReader(source):
            for k, field in zip("xyz", ["lon","lat","depth"]):
                row[k] = row[field]
            days.setdefault(date.fromisoformat(row["date"]), []).append(row)
    assert len(days) == case["days"] and sum(map(len,days.values())) == case["total"]
    assert list(days) == [min(days)+timedelta(days=k) for k in range(len(days))]
    frames = [frame(case, day, rows) for day, rows in days.items()]
    target = HERE / "animations" / (case["stem"]+".gif")
    # A common palette keeps the axes and track colors stable throughout the GIF.
    sample = Image.new("RGB",(WIDTH,HEIGHT*3))
    for i,k in enumerate((0,len(frames)//2,-1)):
        sample.paste(frames[k],(0,HEIGHT*i))
    palette = sample.quantize(colors=256)
    frames = [im.quantize(palette=palette,dither=Image.Dither.NONE) for im in frames]
    frames[0].save(target,save_all=True,append_images=frames[1:],loop=0,duration=600,
                   optimize=False,disposal=1)
    with Image.open(target) as gif:
        assert gif.n_frames == len(frames) and gif.size == (WIDTH,HEIGHT)
        for i, expected in enumerate(frames):
            gif.seek(i)
            assert gif.info["duration"] == 600
            assert gif.convert("RGB").tobytes() == expected.convert("RGB").tobytes()
    print(target.name, len(days), "days,", case["total"], "voxel-days")
    return dict(file=target.name, frames=len(days), duration_ms=600, total_seconds=round(len(days)*.6,1),
                size=[WIDTH,HEIGHT], bytes=target.stat().st_size)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--julia", default="julia")
    args = parser.parse_args()
    report = HERE / "animation_qa.json"
    with tempfile.TemporaryDirectory() as folder:
        subprocess.run([args.julia, "--startup-file=no", f"--project={HERE.parent}",
                        str(HERE/"volume_frames.jl"), folder], check=True)
        results = {item["file"]:item for item in json.loads(report.read_text())}
        for name in CASES:
            result = render(Path(folder),name)
            results[result["file"]] = result
    report.write_text(json.dumps(list(results.values()),indent=2)+"\n")


if __name__ == "__main__":
    main()
