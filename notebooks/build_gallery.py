"""Build a local, self-contained navigation page from actually exported figures."""
from pathlib import Path
from html import escape

directory = Path(__file__).resolve().parent
topics = [
    ('13_atlantic_neighbors', 'Coastal smoothing', 'Reproduce a saved surface fraction and inspect one coastal neighborhood.'),
    ('14_pacific_tracks', 'Eastern tropical Pacific', 'Track the same 61-day field by daily overlap and direct connectivity.'),
    ('15_dateline_tracks', 'Southern Ocean date line', 'Recover three events and rotate the grid to check longitude wrapping.'),
    ('16_llc_tracks', 'Subsurface North Atlantic', 'Recover four native LLC events and trace a contact between tiles 3 and 11.'),
    ('17_australia_era5', 'Australian heatwave', 'Replay 13 days of ERA5 air temperature and sample a moving disk out to 2R.'),

    ("01_tracking_concepts", "3-D tracking and boundaries", "MATLAB-verified periodic boundaries, splits, and merges; two different 3-D event definitions."),
    ("02_real_3d", "Real three-dimensional data", "400×160×731: occurrence frequency, event statistics, and real event evolution."),
    ("03_regular_4d", "Regular four-dimensional connectivity", "Periodic longitude and depth/time diagonals; exact event membership comparisons."),
    ("04_llc_seams", "Actual LLC90 topology", "Locations, orientation, and exhaustive connectivity checks for 6,910 seams."),
    ("05_auxiliary_spn", "Event boundaries in SPN", "Compare two boundary rules and check the normalized fields against saved results."),
    ("06_validation_performance", "Daily ownership and timing", "Account for 61 cell-days removed by the duration filter, then time two 4-D cases."),
    ("07_tasman_sea_spn", "The full Tasman Sea normalization example", "230 days of SST anomaly, both norm_flag modes, five normalized times, and three complete GIF animations."),
    ("08_direct_motion", "Moving surface cells", "Compare six and 26 neighbors with the overlap tracker."),
    ("09_knn_smoothing", "Ocean neighbors", "Contrast angular windows with spherical KNN at high latitudes."),
    ("10_archived_events", "Archived 4-D events", "Replay a regular-grid event and an LLC90 event across seams."),
    ("11_corner_contacts", "Shared corners", "Distinguish shared edges from vertex-only contacts."),
    ("12_spn_dateline", "Polar sampling at 0°", "Track longitude unwrapping and interpolation buffers."),
]
cards = []
for stem, title, description in topics:
    source = (directory / (stem + ".jl")).read_text()
    guide, = (directory.parent / "examples" / "matlab").glob(stem[:2] + "_*.md")
    images = sorted((directory / "figures").glob(stem[:2] + "_*.png"),
                    key=lambda p: source.find(p.stem))
    figures = "".join(
        f'<figure><a href="figures/{escape(p.name)}"><img loading="lazy" src="figures/{escape(p.name)}" alt="{escape(p.stem)}"></a>'
        f'<figcaption><a href="figures/{escape(p.name)}">PNG</a> · <a href="figures/{escape(p.with_suffix(".pdf").name)}">PDF</a></figcaption></figure>'
        for p in images)
    animations = sorted((directory / "animations").glob(stem[:2] + "_*.gif"))
    animation_links = "".join(f'<a href="animations/{escape(p.name)}">{escape(p.stem)} · GIF</a>' for p in animations)
    cards.append(f'<section><div class="topic"><span>{stem[:2]}</span><h2>{title}</h2></div>'
                 f'<p>{description}</p><nav><a href="html/{stem}.html">View executed notebook</a>'
                 f'<a href="{stem}.ipynb">Jupyter file</a>'
                 f'<a href="../examples/matlab/{guide.name}">MATLAB guide</a>'
                 f'<a href="../examples/matlab/code/walk_{guide.stem}.m">MATLAB script</a>{animation_links}</nav><div class="figures">{figures}</div></section>')
page = '''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>MHWTracking · Notebooks & Figures</title><style>
*{box-sizing:border-box}body{margin:0;background:#f3f6f9;color:#162635;font-family:system-ui,-apple-system,sans-serif;line-height:1.65}
header{background:#102e45;color:white;padding:48px max(24px,calc((100vw - 1250px)/2)) 36px}header p{max-width:850px;color:#cddfe9}
h1{font-size:34px;letter-spacing:-.5px;margin:4px 0}main{max-width:1300px;margin:auto;padding:28px 24px}section{background:white;margin-bottom:28px;padding:24px;border:1px solid #dde5eb;border-radius:14px}
.topic{display:flex;align-items:center;gap:14px}.topic span{background:#e4f3f2;color:#066f71;font-size:22px;font-weight:700;padding:8px 14px;border-radius:8px}h2{margin:0;font-size:24px}nav{display:flex;gap:12px;flex-wrap:wrap;margin:16px 0}a{color:#056977}nav a{background:#edf6f6;padding:8px 16px;text-decoration:none;border-radius:7px}.figures{display:grid;grid-template-columns:minmax(0,1fr);gap:16px}figure{margin:0}img{width:100%;max-width:1120px;margin:auto;display:block;background:white}figcaption{font-size:16px;text-align:center;margin:2px auto 10px}footer{padding:10px 0 30px;color:#52616d;font-size:14px}.tag{font-size:13px;letter-spacing:2px;text-transform:uppercase;color:#8bd3ce}
</style><header><div class="tag">Julia · MATLAB · ocean events</div><h1>MHWTracking · Notebooks & Figures</h1><p>Start with five compact cases from ECCO and ERA5. The collection also includes the Tasman Sea event, algorithm demonstrations and MATLAB comparisons.</p><nav><a href="explorer.html">Explore daily tracks ↗</a></nav></header><main>'''

page += "".join(cards)
page += '<footer>See README.md for the notebook environment and reproduction commands. Each HTML notebook embeds code outputs and figures. Scientific definitions and validation scope are documented in the project docs.</footer></main></html>'
(directory / "gallery.html").write_text(page)
print(f"Gallery: {len(topics)} topics, {sum(len(list((directory / 'figures').glob(stem[:2] + '_*.png'))) for stem,_,_ in topics)} PNG figures")
