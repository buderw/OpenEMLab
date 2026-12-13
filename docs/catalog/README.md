# OpenEMLab 0.3 feature coverage

[Interactive explorer](coverage.html) · [Filterable CSV](coverage.csv) · [Broader product and library index](portfolio.md) · [Build priorities](../ROADMAP.md)

**56 tested (12.0%), 68 limited (14.6%), 341 gaps (73.3%)** across 465 distinct engineering tasks. 124 have at least some implementation. Limited rows earn no fractional credit. Counts measure breadth only, without weighting engineering effort or accuracy.

## By engineering area

| Group | Tested | Limited | Gap | Total |
|---|---:|---:|---:|---:|
| Automation | 9 | 14 | 55 | 78 |
| EM | 13 | 13 | 69 | 95 |
| Geometry | 0 | 7 | 39 | 46 |
| Other | 0 | 0 | 5 | 5 |
| PI | 12 | 8 | 37 | 57 |
| SI | 17 | 19 | 47 | 83 |
| Thermal | 2 | 3 | 47 | 52 |
| Verification | 3 | 4 | 42 | 49 |

## By product family

| Group | Tested | Limited | Gap | Total |
|---|---:|---:|---:|---:|
| Ansys | 38 | 29 | 164 | 231 |
| Celsius | 8 | 12 | 101 | 121 |
| HyperLynx | 15 | 27 | 91 | 133 |
| PyAnsys | 7 | 7 | 32 | 46 |

Vendor rows overlap. Each counts distinct jobs mapped to that vendor, including jobs shared with others. Status is for OpenEMLab's normalized job. A source's specific extra requirements can exceed the normalized job. Vendor coverage does not imply interchangeable solvers.

## How to read the comparison

* **Tested** means the stated engineering operation runs for the supported inputs and has related regression evidence. These tests do not establish vendor parity, standard compliance, hardware correlation or performance at scale.
* **Limited** means there is a narrower implementation, an experimental model or a partial workflow. The scope column names the limitation and the next work.
* **Gap** means the workbench lacks an implemented workflow for that task. Read the corresponding source detail for the expected behavior. A dependency that could eventually implement it does not count as coverage.

The snapshot contains 536 source entries from 76 distinct URLs, checked 2026-12-13. [Siemens HyperLynx](https://www.siemens.com/en-us/products/pcb/hyperlynx/), [Cadence Celsius](https://www.cadence.com/en_US/home/tools/system-analysis/thermal-solutions/celsius-studio.html), [Ansys Electronics](https://www.ansys.com/products/electronics), [PyAEDT](https://aedt.docs.pyansys.com/version/stable/API/index.html) and [PyEDB](https://edb.docs.pyansys.com/version/stable/configuration/index.html) are the center of the review. Source links and paraphrased details accompany every row. Includes related modules and selected release notes, legacy fact sheets and version-specific product help. Some vendor pages require sign-in or redirect.

The unit is a distinct user task, not a menu command, patent, protocol version or license entitlement. We combined equivalent functions across sources while retaining separate rows when the method, input or output changes the task. For example, checking passivity and enforcing it are different operations. The matrix covers publicly documented electronics and adjacent workflows reviewed for this project. It cannot certify every feature across all releases, customer-only manuals, API methods or unrelated Ansys products. An absent vendor tag means no source was mapped here and does not establish that the vendor lacks a feature.

Run `python docs/catalog/build.py` from the project root to regenerate both outputs. The five source JSON files are ordered registries. [assessment.py](assessment.py) records the merges, decisions and evidence links. A source record keeps its original position as its ID. Append records rather than reordering them. Review the mapping on each change.
