# Protein dynamics tutorial using BioExcel Building Blocks (biobb)
This tutorial aims to illustrate how to **analyse the dynamics of a protein** from a Molecular Dynamics (MD) trajectory, step by step, using the **BioExcel Building Blocks library (biobb)** and the **MDDB tools**. The example used is a **10 ns simulation of trypsin bound to its inhibitor BPTI** (PDB code [2PTC](https://www.rcsb.org/structure/2PTC)), downloaded from the **MDDB** database. First, the simulation files are processed, and then the trajectory is used to answer four simple questions: *is the protein stable?*, *which parts of it are flexible?*, *which are its main motions?* and *which different shapes does it adopt?*
***

## Settings

### Biobb modules used

 - [biobb_mddb](https://github.com/bioexcel/biobb_mddb): MDDB workflow building blocks (MddbInputProcessing, MddbRmsds, MddbRgyr, MddbRmsf, MddbPca, MddbClusters).
 - [biobb_io](https://github.com/bioexcel/biobb_io): Tools to fetch biomolecular data from public databases.

### Auxiliary libraries used

* [jupyter](https://jupyter.org/): Free software, open standards, and web services for interactive computing across all programming languages.
* [molviewspec](https://molstar.org/mol-view-spec/): Python toolkit to describe molecular scenes and display them with the [Mol*](https://molstar.org/) viewer in notebooks.
* [plotly](https://plot.ly/python/offline/): Python interactive graphing library integrated in Jupyter notebooks.

### Conda Installation and Launch

```console
git clone https://github.com/bioexcel/biobb_wf_mddb.git
cd biobb_wf_mddb
conda env create -f conda_env/environment.yml
conda activate biobb_wf_mddb
jupyter-notebook biobb_wf_mddb/notebooks/protein_dynamics/biobb_wf_mddb_protein_dynamics.ipynb
```

***
## Pipeline steps
 1. [Input parameters](#input)
 2. [Fetching the simulation from MDDB](#fetch)
 3. [Processing input files](#process)
 4. [Global stability: RMSd and radius of gyration](#stability)
 5. [Local flexibility: RMSf](#rmsf)
 6. [Essential dynamics: PCA](#pca)
 7. [Conformational clustering](#clusters)
 8. [Output files](#output)
 9. [Questions & Comments](#questions)

***
<img src="https://bioexcel.eu/wp-content/uploads/2019/04/Bioexcell_logo_1080px_transp.png" alt="Bioexcel2 logo"
	title="Bioexcel2 logo" width="400" />
***

## Initializing colab
The cell below is used only in case this notebook is executed via **Google Colab**. This process can take a **few minutes** since **miniforge** is **downloaded** and **installed** first, and then the **conda environment** must be created.


```python
# Only executed when using google colab
import sys
import os
if 'google.colab' in sys.modules:
  !git clone https://github.com/bioexcel/biobb_wf_mddb.git
  !wget https://github.com/conda-forge/miniforge/releases/download/26.1.0-0/Miniforge3-26.1.0-0-Linux-x86_64.sh
  !bash Miniforge3-26.1.0-0-Linux-x86_64.sh -b -p /usr/local/miniforge
  pyver = "%d.%d" % sys.version_info[:2]  # Colab's Python, read when the cell runs
  !/usr/local/miniforge/condabin/mamba create -f biobb_wf_mddb/conda_env/environment.yml python={pyver} -y
  %env PATH=/usr/local/bin:/opt/bin:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin:/tools/node/bin:/tools/google-cloud-sdk/bin:/usr/local/miniforge/envs/biobb_wf_mddb/bin/gromacs_mddb:/usr/local/miniforge/envs/biobb_wf_mddb/bin
  _ = (sys.path.append(f"/usr/local/miniforge/envs/biobb_wf_mddb/lib/python{pyver}/site-packages/"))
  os.chdir('/content/biobb_wf_mddb/biobb_wf_mddb/notebooks/protein_dynamics')
```

<a id="input"></a>
## Input parameters
The simulation analysed in this tutorial is **downloaded** from the **MDDB** (Molecular Dynamics Data Bank), the European database of molecular dynamics simulations, which can be browsed in [MDposit](https://mdposit.mddbr.eu). Every simulation in MDDB has an **accession** (e.g. `MD-A000UT`).

**Input parameters** needed:
 - **project_id**: MDDB accession of the simulation (a 10 ns simulation of trypsin bound to the BPTI inhibitor, from the MoDEL dataset).
 - **frames**: frames of the trajectory to download, as `start:end:step` (here 1 out of every 100 frames, i.e. 100 frames). Fewer frames make the tutorial **faster**.

To analyse **another simulation**, just change the accession (and the format of its topology, see the [next step](#fetch)).


```python
# MDDB accession of the simulation and frames to download (start:end:step)
project_id = 'MD-A000UT'
frames = '1:10000:100'

# Raw files downloaded from MDDB
raw_structure_filepath = f'{project_id}_structure.pdb'
raw_trajectory_filepath = f'{project_id}_trajectory.xtc'
raw_topology_filepath = f'{project_id}_topology.prmtop'
# Processed files
processed_topology_filepath = 'topology.prmtop'
processed_trajectory_filepath = 'trajectory.xtc'
processed_structure_filepath = 'structure.cif'
```

<a id="fetch"></a>
***
## Fetching the simulation from MDDB
Downloading the **simulation** from the **MDDB** database:<br>
- The **structure** (pdb file): the atoms of the system and their coordinates.
- The **trajectory** (xtc file): only the requested **frames**.
- The **topology** (here an **Amber prmtop** file): the force field parameters of the system, such as the **atom charges** and the **bonds**. It is one of the files of the simulation, so it is requested as an **extra file**. Check the files of other simulations in [MDposit](https://mdposit.mddbr.eu), since some of them have a different topology format (prmtop, tpr, top, psf).

The `mdposit` node is the **global** MDDB entry point: it finds the MDDB node where the simulation is stored.
***
**Building Blocks** used:
 - [MDDB](https://biobb-io.readthedocs.io/en/latest/api.html#module-api.mddb) from **biobb_io.api.mddb**
***


```python
# Downloading the simulation from MDDB
from biobb_io.api.mddb import mddb

prop = {
    'project_id': project_id,
    'node_id': 'mdposit',
    'frames': frames,
    # Extra files of the simulation to download: (file name in MDDB, local path)
    'extra_files': [('topology.prmtop', raw_topology_filepath)]
}

mddb(output_top_path=raw_structure_filepath,
     output_trj_path=raw_trajectory_filepath,
     properties=prop)
```

<a id="process"></a>
***
## Processing input files
Before analysing anything, the **raw simulation files** (they come from different MD programs and can have different formats) are converted into a **common set of files** that all the other MDDB tools understand:<br>
- A **topology** (here an Amber prmtop file): who the atoms are and how they are connected.
- A **structure** (mmCIF file): the first snapshot of the system.
- A **trajectory** (xtc file): all the snapshots (frames) of the simulation.

The building block can also **remove water and ions** (*filter*), **fix periodicity issues** so molecules do not look broken across the box (*image*) and **superimpose all the frames** on a reference so the molecule does not drift or rotate (*fit*). These three clean-up options are switched **off** here because the simulations stored in MDDB have already been processed.

***
**Building Blocks** used:
 - [MddbInputProcessing](https://biobb-mddb.readthedocs.io/en/latest/workflow.html#module-workflow.mddb_input_processing) from **biobb_mddb.workflow.mddb_input_processing**
***


```python
from biobb_mddb.workflow.mddb_input_processing import mddb_input_processing

prop = {
    'filter': False,
    'image': False,
    'fit': False,
}

mddb_input_processing(
    input_topology_filepath=raw_topology_filepath,
    input_trajectory_filepath=raw_trajectory_filepath,
    output_topology_filepath=processed_topology_filepath,
    output_trajectory_filepath=processed_trajectory_filepath,
    output_structure_filepath=processed_structure_filepath,
    properties=prop)
```

### Visualizing 3D structure and trajectory
Visualizing the processed **structure** and playing the processed **trajectory** using **Mol\***.<br>
The trajectory **plays automatically in a loop**. Use the **stop** button at the top left of the viewer to pause it and step through individual frames, and the **mouse** to rotate (left button), zoom (wheel) and move (right button) the molecule.


```python
# Show trajectory
import subprocess
from pathlib import Path
import molviewspec as mvs

# Number of frames of the processed trajectory (from GROMACS gmx check)
check = subprocess.run(['gmx', 'check', '-f', processed_trajectory_filepath], capture_output=True, text=True)
n_frames = int(next(line.split()[1] for line in check.stderr.splitlines() if line.startswith('Coords')))

builder = mvs.create_builder()
# Processed trajectory coordinates
builder.download(url=processed_trajectory_filepath).parse(format='xtc').coordinates(ref='trajectory')
# Processed structure used as topology
structure = builder.download(url=processed_structure_filepath).parse(format='mmcif').model_structure(coordinates_ref='trajectory', ref='structure')
# Protein cartoon coloured by chain
structure.component(selector='protein').representation(type='cartoon').color(custom={'molstar_color_theme_name': 'chain-id'})
# Play the trajectory in a loop (100 ms per frame)
builder.animation(autoplay=True, loop=True).interpolate(
    kind='scalar', target_ref='structure', property='model_index',
    start=0, end=n_frames - 1, discrete=True, duration_ms=n_frames * 100
)
data = {
    processed_structure_filepath: Path(processed_structure_filepath).read_bytes(),
    processed_trajectory_filepath: Path(processed_trajectory_filepath).read_bytes()
}
builder.molstar_notebook(data=data, width='100%', height=600)
```

<img src='_static/protein_dynamics/molstar1.png'></img>

<a id="stability"></a>
***
## Global stability: RMSd and radius of gyration
Two simple numbers tell us **how stable the protein is** during the simulation:<br>
- **RMSd** (Root Mean Square deviation): *how far* the protein has moved from a reference structure. It is calculated against the **first frame** and against the **average structure**.
- **Radius of gyration (Rgyr)**: *how compact* the protein is. It is calculated for the whole molecule and also along each axis (x, y, z).
***
**Building Blocks** used:
 - [MddbRmsds](https://biobb-mddb.readthedocs.io/en/latest/workflow.html#module-workflow.mddb_rmsds) from **biobb_mddb.workflow.mddb_rmsds**
 - [MddbRgyr](https://biobb-mddb.readthedocs.io/en/latest/workflow.html#module-workflow.mddb_rgyr) from **biobb_mddb.workflow.mddb_rgyr**
***


```python
from biobb_mddb.workflow.mddb_rmsds import mddb_rmsds
from biobb_mddb.workflow.mddb_rgyr import mddb_rgyr

rmsds_results = 'rmsds.json'
rgyr_results = 'rgyr.json'

mddb_rmsds(
    input_topology_filepath=processed_topology_filepath,
    input_structure_filepath=processed_structure_filepath,
    input_trajectory_filepath=processed_trajectory_filepath,
    output_analysis_filepath=rmsds_results)

mddb_rgyr(
    input_topology_filepath=processed_topology_filepath,
    input_structure_filepath=processed_structure_filepath,
    input_trajectory_filepath=processed_trajectory_filepath,
    output_analysis_filepath=rgyr_results)
```

### Visualizing analysis results
RMSd (against the first frame and the average structure) and radius of gyration along the trajectory.<br>
**How to read it:** an RMSd that **grows and then levels off** means the protein has settled into a stable state; an RMSd that keeps growing means it is still changing. A **constant Rgyr** means the protein keeps its compactness, while a **growing Rgyr** means it is unfolding or opening up. Hover over the lines to see the exact values.


```python
import json
import plotly.graph_objects as go
from plotly.subplots import make_subplots

with open(rmsds_results) as f:
    rmsds_data = json.load(f)
with open(rgyr_results) as f:
    rgyr_data = json.load(f)

fig = make_subplots(rows=1, cols=2, subplot_titles=('RMSd', 'Radius of gyration'))
for rmsd in rmsds_data['data']:
    frames = list(range(rmsds_data['start'], rmsds_data['start'] + len(rmsd['means']) * rmsds_data['step'], rmsds_data['step']))
    fig.add_trace(go.Scatter(x=frames, y=rmsd['means'], mode='lines', name=f"RMSd vs {rmsd['reference']}"), row=1, col=1)
frames = list(range(rgyr_data['start'], rgyr_data['start'] + len(rgyr_data['y']['rgyr']['data']) * rgyr_data['step'], rgyr_data['step']))
for key, y in rgyr_data['y'].items():
    fig.add_trace(go.Scatter(x=frames, y=y['data'], mode='lines', name=key), row=1, col=2)
fig.update_xaxes(title_text='Frame')
fig.update_yaxes(title_text='RMSd (Å)', row=1, col=1)
fig.update_yaxes(title_text='Rgyr (nm)', row=1, col=2)
fig.update_layout(hovermode='x unified')
fig.show()
```

<img src='_static/protein_dynamics/plot1.png'></img>

<a id="rmsf"></a>
***
## Local flexibility: RMSf
While the RMSd describes the protein as a whole, the **RMSf** (Root Mean Square fluctuation) tells us **which parts are the most flexible**. It measures how much **each atom moves** around its average position during the simulation.
***
**Building Blocks** used:
 - [MddbRmsf](https://biobb-mddb.readthedocs.io/en/latest/workflow.html#module-workflow.mddb_rmsf) from **biobb_mddb.workflow.mddb_rmsf**
***


```python
from biobb_mddb.workflow.mddb_rmsf import mddb_rmsf

rmsf_results = 'rmsf.json'

mddb_rmsf(
    input_topology_filepath=processed_topology_filepath,
    input_structure_filepath=processed_structure_filepath,
    input_trajectory_filepath=processed_trajectory_filepath,
    output_analysis_filepath=rmsf_results)
```

### Visualizing analysis results
RMSf of every atom.<br>
**How to read it:** **peaks** correspond to the most flexible regions (typically loops and the ends of the chain), and **valleys** to the most rigid ones (typically the core of the protein).


```python
import json
import plotly.graph_objects as go
from plotly.subplots import make_subplots

with open(rmsf_results) as f:
    rmsf_data = json.load(f)['y']['rmsf']['data']

fig = go.Figure(go.Scatter(x=list(range(len(rmsf_data))), y=rmsf_data, mode='lines', line=dict(width=1.5), name='RMSf'))
fig.update_layout(title='RMSf per atom', xaxis_title='Atom index', yaxis_title='RMSf (Å)')
fig.show()
```

<img src='_static/protein_dynamics/plot2.png'></img>

<a id="pca"></a>
***
## Essential dynamics: PCA
A protein does not move randomly: most of its motion can be described by **a few collective movements**. The **Principal Component Analysis (PCA)** of the backbone finds those movements, ordered from the one that explains the most motion (PC1) to the least. The block also writes the trajectory **projected over the first principal components**, ready to be plotted.
***
**Building Blocks** used:
 - [MddbPca](https://biobb-mddb.readthedocs.io/en/latest/workflow.html#module-workflow.mddb_pca) from **biobb_mddb.workflow.mddb_pca**
***


```python
from biobb_mddb.workflow.mddb_pca import mddb_pca

pca_results = 'pca.json'
pca_projections = 'pca_projections.zip'

mddb_pca(
    input_topology_filepath=processed_topology_filepath,
    input_structure_filepath=processed_structure_filepath,
    input_trajectory_filepath=processed_trajectory_filepath,
    output_analysis_filepath=pca_results,
    output_projections_zip_path=pca_projections)
```

### Visualizing analysis results
Percentage of the variance explained by each principal component.<br>
**How to read it:** each bar tells how much of the total motion is explained by that component. If the **first bars are high**, the dynamics of the protein can be summarised by just a few movements.


```python
import json
import plotly.graph_objects as go
from plotly.subplots import make_subplots

with open(pca_results) as f:
    eigenvalues = json.load(f)['data']['eigenvalues']
total = sum(eigenvalues)
variance = [100 * e / total for e in eigenvalues]

fig = go.Figure(go.Bar(x=[f'PC{i + 1}' for i in range(10)], y=variance[:10]))
fig.update_layout(title='Explained variance (first 10 components)', yaxis_title='Variance (%)')
fig.show()
```

<img src='_static/protein_dynamics/plot3.png'></img>

<a id="clusters"></a>
***
## Conformational clustering
During a simulation the protein visits many shapes (*conformations*). This step **groups the frames that look alike into clusters**, so we can know **which shapes the protein adopts** and **how often**. The clustering is done for the **whole protein** (using its Cα atoms) and, separately, for the **interface of every interaction** (here, the interface between **trypsin** and **BPTI**). The interaction is defined by a **name**, its **two agents** and a **selection** for each of them, written with the [VMD selection language](https://www.ks.uiuc.edu/Research/vmd/vmd-1.9.2/ug/node193.html): trypsin is chain A and BPTI is chain B.
***
**Building Blocks** used:
 - [MddbClusters](https://biobb-mddb.readthedocs.io/en/latest/workflow.html#module-workflow.mddb_clusters) from **biobb_mddb.workflow.mddb_clusters**
***


```python
from biobb_mddb.workflow.mddb_clusters import mddb_clusters

clusters_results = 'clusters.zip'

# Interaction between trypsin (chain A) and its inhibitor BPTI (chain B)
prop = {
    'interactions': [{
        'name': 'trypsin-BPTI interaction',
        'agent_1': 'Trypsin', 'selection_1': 'chain A',
        'agent_2': 'BPTI', 'selection_2': 'chain B'
    }]
}

mddb_clusters(
    input_topology_filepath=processed_topology_filepath,
    input_structure_filepath=processed_structure_filepath,
    input_trajectory_filepath=processed_trajectory_filepath,
    output_analysis_zip_path=clusters_results,
    properties=prop)
```

### Visualizing analysis results
Cluster of every frame (overall clustering of the whole protein) and its population.<br>
**How to read it:** the **left plot** shows to which cluster each frame belongs, so jumps between clusters reveal *when* the protein changes shape. The **right plot** shows how many frames each cluster contains, i.e. **which shapes are the most populated**.


```python
import json
import plotly.graph_objects as go
from plotly.subplots import make_subplots
import zipfile

with zipfile.ZipFile(clusters_results) as z:
    overall = json.load(z.open('mda.clusters_00.json'))

n_frames = max(max(cl['frames']) for cl in overall['clusters']) + 1
frame_cluster = [None] * n_frames
for i, cl in enumerate(overall['clusters']):
    for frame in cl['frames']:
        frame_cluster[frame] = i

fig = make_subplots(rows=1, cols=2, subplot_titles=('Cluster along time', 'Cluster population'))
fig.add_trace(go.Scatter(x=list(range(n_frames)), y=frame_cluster, mode='markers', name='Cluster'), row=1, col=1)
fig.add_trace(go.Bar(x=[f'Cluster {i}' for i in range(len(overall['clusters']))],
                     y=[len(cl['frames']) for cl in overall['clusters']], name='Frames'), row=1, col=2)
fig.update_xaxes(title_text='Frame', row=1, col=1)
fig.update_yaxes(title_text='Cluster', dtick=1, row=1, col=1)
fig.update_yaxes(title_text='Frames', row=1, col=2)
fig.show()
```

<img src='_static/protein_dynamics/plot4.png'></img>

<a id="output"></a>
## Output files

Important **Output files** generated:
 - **raw_structure_filepath**, **raw_trajectory_filepath** and **raw_topology_filepath** (`<project_id>_structure.pdb`, `<project_id>_trajectory.xtc`, `<project_id>_topology.<format>`): **Simulation files** downloaded from MDDB.
 - **processed_topology_filepath** (topology.prmtop), **processed_trajectory_filepath** (trajectory.xtc), **processed_structure_filepath** (structure.cif): **Processed system** (topology, trajectory and structure) used by all the analyses.

**Analysis** output files generated:
 - **rmsds_results** (rmsds.json): **RMSd** along time against the first frame and the average structure.
 - **rgyr_results** (rgyr.json): **Radius of gyration** along time.
 - **rmsf_results** (rmsf.json): **RMSf** of every atom.
 - **pca_results** (pca.json) and **pca_projections** (pca_projections.zip): **Eigenvalues** of the principal components and **trajectory projections** over them.
 - **clusters_results** (clusters.zip): **Cluster summary**, per-region cluster files and screenshots.

***
<a id="questions"></a>

## Questions & Comments

Questions, issues, suggestions and comments are really welcome!

* GitHub issues:
    * [https://github.com/bioexcel/biobb](https://github.com/bioexcel/biobb)

* BioExcel forum:
    * [https://ask.bioexcel.eu/c/BioExcel-Building-Blocks-library](https://ask.bioexcel.eu/c/BioExcel-Building-Blocks-library)
