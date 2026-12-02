"""Write the docs tutorial markdown of an executed notebook, with static images of its outputs.

Usage: make_docs.py <executed.ipynb> <name> <docs/source dir> <chrome binary>

Like the other biobb workflows, interactive outputs are replaced by images in _static/<name>/:
plotly figures are exported with kaleido and Mol* viewers are captured with headless Chrome.
Printed results (cells with print) are kept as text.
"""
import json
import socket
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import nbformat
import plotly.io as pio
from PIL import Image, ImageChops

nb_path, name, source_dir, chrome = sys.argv[1:]
static_dir = Path(source_dir) / '_static' / name
static_dir.mkdir(parents=True, exist_ok=True)
nb = nbformat.read(nb_path, as_version=4)


def screenshot_molstar(html_div: str, js: str, png: Path):
    """Render the Mol* viewer output in headless Chrome and save a screenshot."""
    # The page is served over HTTP: from file:// the viewer iframe (a blob URL) does not load
    with tempfile.TemporaryDirectory() as tmp:
        page = Path(tmp) / 'viewer.html'
        page.write_text(f'<!DOCTYPE html><html><body style="margin:0">{html_div}<script>{js}</script></body></html>')
        with socket.socket() as s:
            s.bind(('127.0.0.1', 0))
            port = s.getsockname()[1]
        server = subprocess.Popen([sys.executable, '-m', 'http.server', str(port), '--bind', '127.0.0.1', '--directory', tmp],
                                  stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        try:
            time.sleep(1)
            subprocess.run([chrome, '--headless=new', '--no-sandbox', '--use-angle=swiftshader', '--enable-unsafe-swiftshader',
                            '--hide-scrollbars', '--window-size=1000,602', '--virtual-time-budget=30000',
                            f'--user-data-dir={tmp}/profile', f'--screenshot={png}', f'http://127.0.0.1:{port}/viewer.html'],
                           check=True, capture_output=True, timeout=300)
        finally:
            server.terminate()
    if not png.exists():
        raise RuntimeError(f'Chrome did not write the screenshot {png}')
    # The viewer does not fill the bottom of its iframe: remove the blank rows below it
    image = Image.open(png).convert('RGB')
    blank = ImageChops.difference(image, Image.new('RGB', image.size, (255, 255, 255))).getbbox()
    image.crop((0, 0, image.width, blank[3])).save(png)


lines = []
plots = viewers = 0
for cell in nb.cells:
    if cell.cell_type == 'markdown':
        lines += [cell.source, '']
        continue
    lines += ['', '```python', cell.source, '```', '']
    outputs = cell.get('outputs', [])
    if 'print(' in cell.source:
        text = ''.join(o.text for o in outputs if o.output_type == 'stream' and o.name == 'stdout')
        # Keep only the lines printed by the cell, not the logs of the building blocks
        printed = [line for line in text.splitlines() if not line.startswith('20') and 'Warning' not in line and 'warn' not in line]
        if printed:
            lines += ['```', *printed, '```', '']
    html = [o.data['text/html'] for o in outputs if 'text/html' in o.get('data', {})]
    js = [o.data['application/javascript'] for o in outputs if 'application/javascript' in o.get('data', {})]
    if html and js:
        viewers += 1
        png = static_dir / f'molstar{viewers}.png'
        screenshot_molstar(html[0], js[0], png)
        lines += [f"<img src='_static/{name}/{png.name}'></img>", '']
    for o in outputs:
        if 'application/vnd.plotly.v1+json' in o.get('data', {}):
            plots += 1
            png = static_dir / f'plot{plots}.png'
            fig = pio.from_json(json.dumps(o.data['application/vnd.plotly.v1+json']))
            fig.write_image(png, width=1000, height=500)
            lines += [f"<img src='_static/{name}/{png.name}'></img>", '']

(Path(source_dir) / f'{name}_tutorial.md').write_text('\n'.join(lines).rstrip('\n') + '\n')
print(f'{name}: {viewers} viewers, {plots} plots')
