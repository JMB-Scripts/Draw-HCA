# Draw-HCA
Hydrophobic Cluster Analysis. A lightweight Python implementation of DrawHCA, created with a simple goal: to prevent useful scientific tools from becoming extinct

# Server

I set up a small server for time to time use and lost this piece of software.
you can find here:

https://jmb-scripts.github.io/Draw-HCA/

For large scale use the python script

# drawhca.py

A minimal, single-file Python replacement for **drawHCA**: it draws a
Hydrophobic Cluster Analysis (HCA) plot from a FASTA file and colors the clusters.

```bash
pip install matplotlib
python drawhca.py myseq.fasta            # -> <seqname>.svg
python drawhca.py myseq.fasta -f pdf     # svg | pdf | ps | eps | png
python drawhca.py myseq.fasta -o fig.pdf
python drawhca.py myseq.fasta -c         # each cluster filled with its own color
```

Default look: D/E red, K/R/H blue, hydrophobic residues green, prolines as red
stars, cysteines in bold, clusters outlined in black.

One output file is created for each sequence in the FASTA file.

## Options

| option | effect |
|---|---|
| `-f FORMAT` | svg (default), pdf, ps, eps, png |
| `-o FILE` | output name; the extension sets the format |
| `-w N` | residues per row (default 0 = whole sequence on one row, like the original); rows never split a cluster |
| `--dx X` | horizontal spacing between residues (default 0.8, compact like the original drawhca; 1.5 = wider) |
| `--font NAME` | letter font (default Times New Roman, like the original; C always in Helvetica bold) |
| `--fontsize X` | letter size (default 2.2) |
| `--bold` | all letters in bold |
| `--cys` | count Cys as hydrophobic |
| `-c`, `--clusters` | fill each cluster with a different color |
| `--mono '#9ecae1'` | fill all clusters with one color |
| `--plain` | all letters in black |
| `--no-flip` | do not mirror the helical net vertically (mirrored, publication-style layout is the default) |

## Method

Residues are placed on an α-helix (100° per residue, 3.6 residues per turn).
The cylinder is cut open, unrolled and duplicated, so every residue appears twice.
Hydrophobic residues (V I L F M Y W) that are neighbours on the net
(i±1, i±3, i±4) are joined into clusters. A proline between two residues breaks
the link, and 4 or more non-hydrophobic residues in a row always separate
clusters. Isolated hydrophobic residues are circled too.

Symbols: P ★, G ◆, T □, S ⊡.

## Ouput

<img width="800" height="116" alt="image" src="https://github.com/user-attachments/assets/3c7fb930-ad91-4e43-aa75-95f40f57935a" />

<img width="419" height="113" alt="image" src="https://github.com/user-attachments/assets/978e32a0-db31-4b2d-9474-640b5ce3ea44" />


## Editing

In SVG, PDF and PS output, letters remain real text. In SVG files, each cluster
is a named object (`cluster_N_fill`, `cluster_N_outline`), so you can recolor
or move it in Inkscape or Illustrator.

## References
If it's usefull for you please cite only the ones below :

- Gaboriaud C. et al. (1987) *FEBS Lett* 224:149–155.
- Callebaut I. et al. (1997) *Cell Mol Life Sci* 53:621–645.
  
- Thx a lot to them, HCA helps me so many time that I can't count. 
