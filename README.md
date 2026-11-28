# R103 · CT-guided correction for VC3D edge extensions

When a VC3D mesh drifts onto a neighbouring papyrus sheet, an ink detector may sample the wrong page. R103 uses the local CT and the original starting edge to reposition the newly extended strip. It produces a standard `tifxyz` surface that can be reopened on the same scan in VC3D.

**November 2026 Progress Prize.** The 21 November submission measured how much of a strip stayed on the target sheet in PHerc. Paris. 4. The 28 November update tests the correction with four VC3D settings on PHerc. 172 and 332. [Four-setting comparison and reproduction commands](native-comparison/README.md) · [Apply R103 to your own strip](docs/REPRODUCE.md#apply-r103-to-an-existing-surface)

## Benchmark results

| Scrolls and question | Result |
| --- | --- |
| **PHerc. Paris. 4** · How much of the extension lies on the annotated target sheet? | On 28 starts in seven previously unused regions, mean target-sheet area rose from **532.46 to 589.64 voxel² (+10.7%)** with R103. Mean area on another sheet fell from **0.89 to 0.11 voxel²**. |
| **PHerc. 172 and 332** · How far does a strip follow a manually traced fibre? | On 48 starts in 16 regions, the mean longest run rose from **14.48 to 20.29 stations (+40.1%)** with R103 in projection mode. The simpler R094 correction averaged **20.65**. |
| **Same 48 starts, three additional settings** · Does the gain persist when VC3D grows the strip differently? | With R103 the mean run increased by **36.2%** in midpoint, **36.2%** in Heun and **37.0%** in RK4 over the matching native extension. R094 had the higher pooled mean in all four settings. |

On nine starts, at least one R103 setting reached 30 consecutive fibre stations out of 41 and all eight native VC3D configurations fell short. On three other starts, native VC3D reached that threshold and all four R103 outputs fell short. R094 also passed six of the nine R103 cases. Across all tested outputs, **three starts passed only with R103 and three others only with R094**. This comparison looks across settings after scoring. The third row above uses fixed settings on previously studied data. These experiments measure local geometry. Ink legibility has not been evaluated. [Threshold results](native-comparison/README.md#which-starts-crossed-the-threshold) · [R094 results by scroll and region](r094/README.md) · [All 768 score records](native-comparison/scores.csv)

## Inspect the result

**PHerc. Paris. 4.** The two examples below gained 227.50 voxel² and lost 56.00 voxel² of target-sheet area. The loss was the largest in the panel. Each column shows CT sampled along the surfaces and a section through both meshes. [Download the 3D and CT viewer](r103-3d.html?raw=1) (open the HTML locally) · [Rebuild either case](docs/REPRODUCE.md#the-28-forward-comparisons)

![Paris. 4 target-area gain and loss, with the CT sampled along the native and corrected strips and a longitudinal cross-section](r103-before-after.png)

**PHerc. 172 and 332.** At the same midpoint setting, the longest run changed from **8 to 41** stations in one example and **41 to 15** in the other. A station counts when it lies within two voxels of a triangle of the extended strip. The comparison page includes both distance curves, a slow 3D rotation and a command to open either case in VC3D. [Inspect both examples](native-comparison/README.md#inspect-a-gain-and-a-loss)

## Reproduce the results

From the root of a downloaded copy, run these two commands with Python 3. They read the bundled files and require no additional packages or source scans.

```sh
python3 results/summarize.py
python3 native-comparison/verify.py
```

The first recomputes the Paris. 4 area comparison. The second recalculates the four-setting summaries and checks **192 R103 replay records** (48 starts × 4 settings). In the recorded replay, the selected and best-fit mesh hashes matched all 192 original calls on saved parents. To measure the geometry from the reference annotations or regenerate meshes from the official CT, use the instructions for the corresponding panel. [Paris. 4](docs/REPRODUCE.md) · [PHerc. 172 and 332](native-comparison/README.md#reproduce-the-results)

## How it works

R094 applies one CT-guided displacement per mesh row. R103 also estimates shifts along five tracks, smooths them across the strip and joins compatible left and right halves. Four interleaved tracks evaluate the CT fit and select between that surface and R094. Both retain the starting edge. The corrector uses no training or sheet mask at inference. The benchmarks used annotated starting locations. [R103 source](r103/corrector.py) · [R094 method and examples](r094/README.md) · [CT profile scoring](r103/profiles.py)

## Data and attribution

The Paris. 4 volumes and the PHerc. 332 scan are from EduceLab-Scrolls, EduceLab / University of Kentucky. Vesuvius Challenge provides the sheet labels, fibre-skeleton dataset and VC3D. The benchmark pins the historical `vc_extend_edge` build. Obtain source CT and human annotations from their official providers. [Parsons et al., *EduceLab-Scrolls*](https://doi.org/10.48550/arXiv.2304.02084) · [Fibre dataset](https://dl.ash2txt.org/datasets/fiber-skeletons/Dataset004_sk-fibers-binary-20250728/) · [Data terms](https://dl.ash2txt.org/LICENSE.txt) · [VC3D benchmark build](https://github.com/ScrollPrize/villa/tree/97fb9336c8898be27e78eff8cd23ce5e7185ec0a)
