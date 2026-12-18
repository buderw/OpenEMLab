# Public PCB measurement inventory

Start with the [hardware workflows](HARDWARE.md). The sources below support
different kinds of checks. A four-port file can represent one aggressor path,
a fixture extraction or a repeated sweep. File counts do not count boards.
Publisher-controlled measurements stay outside Git.

See [PCB material correlation](STRIPLINE_MATERIALS.md) for runnable I-Tera, FR408HR and Nelco checks.

## Highest priority for differential channels

| Source and data | What is available | Simulation use and limitations |
|---|---|---|
| [TE chip-to-module test vehicle](https://www.ieee802.org/3/100GEL/public/18_01/tracy_100GEL_01a_0118.pdf) · [L2 microvia](https://www.ieee802.org/3/100GEL/public/tools/c2m/tracy_100GEL_06_0118.zip) · [L15 long barrel](https://www.ieee802.org/3/100GEL/public/tools/c2m/tracy_100GEL_02_0118.zip) | Megtron 7N, 16-layer host, six-layer module, SMT OSFP. Each archive has six through paths and ten crosstalk files. | Strong via comparison candidate. Match the entire path. Direction, pin, layer and via differ. The slide deck and text disagree on some dimensions and via terminology. Require geometry confirmation for a via-only claim. |
| [Wilder January 2026](https://www.ieee802.org/3/dj/public/26_01/mammenga_3dj_01_2601.pdf) · [archive](https://www.ieee802.org/3/dj/public/tools/MTF/mammenga_3dj_02_2601.zip) | OSFP 1.6T connector 1. Sixteen throughs at each of two bandwidths, 128 NEXT, 112 FEXT and 17 characterization files. | Best match for fixture and crosstalk analysis. The 110 GHz through headers specify near P/N and far P/N order 1,3,2,4. Confirm aggressor mapping separately. No complete connector CAD. |
| [Wilder December 2025](https://www.ieee802.org/3/dj/public/adhoc/electrical/25_1216/mammenga_3dj_adhoc_01_251216.pdf) · [archive](https://www.ieee802.org/3/dj/public/tools/MTF/mammenga_3dj_adhoc_02_251216.zip) | Two OSFP connector configurations. 48 mated sweeps and 34 characterization files. | Compare fixture families. January remeasures connector 1. Avoid treating repeated bandwidths as separate boards. |
| [Wilder September 2025](https://www.ieee802.org/3/dj/public/tools/MTF/mammenga_3dj_02_2509.pdf) · [archive](https://www.ieee802.org/3/dj/public/tools/MTF/mammenga_3dj_01_2509.zip) | 16 mated OSFP sweeps and 17 separate characterization files. | Earlier fixture generation. Verify its own port map before comparing revisions. |
| [Cisco measured boards](https://www.ieee802.org/3/ck/public/18_11/kareti_3ck_01a_1118.pdf) · [traditional](https://www.ieee802.org/3/ck/public/tools/backplane/kareti_3ck_01_1118_backplane.zip) · [orthogonal update](https://www.ieee802.org/3/ck/public/tools/backplane/kareti_3ck_01a_1118_orthoUpdated.zip) · [cabled](https://www.ieee802.org/3/ck/public/tools/backplane/kareti_3ck_01_1118_cabledBP.zip) | Backdrilled Megtron 7 boards. 171, 286 and 171 four-port files respectively. | Multi-aggressor and architecture comparisons. Cabled cases include non-PCB losses. Use the corrected orthogonal set and check the readmes. |
| [TE measured 2011](https://www.ieee802.org/3/100GCU/public/ChannelData/TEC_11_0512/shanbhag_02_0511.pdf) · [archive](https://www.ieee802.org/3/100GCU/public/ChannelData/TEC_11_0512/shanbhag_01_0511.zip) | Megtron 6, VLP daughtercards, HVLP backplane, counterbores, 11 files. | Compare complete launches. Different trace geometry and board construction prevent attributing changes to foil alone. |
| [Emerson ATCA](https://www.ieee802.org/3/100GCU/public/ChannelData/emerson_11_0928/meier_01_1011.pdf) · [archive](https://www.ieee802.org/3/100GCU/public/ChannelData/emerson_11_0928/meier_02_1011.zip) | Three nested link archives. | Measured system benchmark. Inner files pending review and excluded from counts. |

The nine non-nested archives above contain 1,075 S4P entries. The inventory
is based on ZIP directories. It does not establish the quality or provenance
of each file. The [April 2011 TE Megtron/Nelco comparison](https://www.ieee802.org/3/100GCU/public/ChannelData/TEC_11_0428/shanbhag_03_0411.pdf)
explicitly uses simulated material data. Exclude it from hardware scoring.

## Material and geometry controls

* [Scikit-rf 2017](https://scikit-rf.readthedocs.io/en/latest/examples/networktheory/Correlating%20microstripline%20model%20to%20measurement.html)
  and [2018](https://scikit-rf.readthedocs.io/en/latest/examples/networktheory/Time%20domain%20reflectometry%2C%20measurement%20vs%20simulation.html)
  provide measured 100 and 200 mm FR-4 microstrips with 3 mm width and
  50 µm copper. The second campaign includes a stepped DUT. Run
  `python -m benchmarks.coupon_transfer` to download four pinned traces
  and fit 2017 endpoint propagation from 0.5 to 3 GHz. For 2018, change
  height from 1.55 to 1.50 mm and freeze material parameters. Inspect
  `runs/coupon_transfer/report.html`. The score covers frequencies above
  3 GHz to 10 GHz. Launch cancellation assumes repeatable fixtures.
* [Ring resonator with and without mask](https://github.com/daskals/Substrate-Permittivity-Extraction-Using-Ring-Resonator)
  supplies KiCad geometry and measured resonances. Run the [3D ring benchmark](RING.md) to compare nominal-stack
  predictions, feed loading and mask sensitivity with measured peaks.
* [Signal Microwave P370](https://signalmicrowave.com/plug-and-play-de-embedding-kit)
  offers geometry for via, Beatty and fixture standards. The matching raw
  measurement package was not confirmed.
* [Drexel flexible conductor](https://github.com/drexelwireless/RF-sheet-resistance)
  has an S2P sample. Verify the actual length before transferring dimensions
  from its paper.

## Foil studies with measured figures or tables

These are candidates for manually checked curve or point comparisons.
Do not treat plotted values as raw VNA sweeps or convert RMS to Rz or
Huray sphere radius without a stated model.

| Source | Control |
|---|---|
| [Rogers copper foils, Fig. 2](https://www.rogerscorp.com/-/media/project/rogerscorp/documents/advanced-electronics-solutions/english/properties---detailed-characteristics/copper-foils-for-high-frequency-circuit-materials.pdf) | Thin LCP microstrip, three copper RMS levels. Prioritize this for isolating surface roughness. |
| [Rogers high-frequency loss, Fig. 2](https://www.rogerscorp.com/-/media/project/rogerscorp/documents/articles/english/advanced-connectivity-solutions/circuit-materials-and-high-frequency-losses-of-pcbs.pdf) | RO4350B standard ED and LoPro microstrip. |
| [Rogers thermal comparison, Table 1](https://www.rogerscorp.com/-/media/project/rogerscorp/documents/articles/english/advanced-connectivity-solutions/keeping-a-gauge-on-pcb-thermal-effects.pdf) | RO4350B, LoPro and FR-4. Separate coated samples from uncoated results. |
| [IPC conductor roughness study](https://www.electronics.org/system/files/technical_resource/E8%26S20_02.pdf) | Six-layer stripline vehicles for studying bias in loss tangent extraction. |
| [DesignCon 2014](https://www.ataitec.com/PDF/5-TH2Paper_NewMethodologyFor25Gbps.364110732.pdf) | FR408 with RTF and Megtron 6 with HVLP. Geometry and connector changes confound foil attribution. |
| [Mixed reference planes](https://www.signalintegrityjournal.com/articles/2215-stackup-beware-case-study-of-the-effects-on-transmission-line-losses-due-to-mixed-reference-plane-roughness?page=2) | I-Tera MT40 measured baseline. Alternative all-VLP predictions are simulations. |
