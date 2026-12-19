# OpenEMLab 0.9.0 feature coverage

[Interactive explorer](coverage.html) · [Filterable CSV](coverage.csv) · [Broader product and library index](portfolio.md) · [Build priorities](../ROADMAP.md)

**181 tested (38.9%), 131 limited (28.2%), 153 gaps (32.9%)** across 465 distinct engineering tasks. 312 have at least some implementation. Limited rows earn no fractional credit. Counts measure breadth only, without weighting engineering effort or accuracy.

The 90% threshold is 419 tasks. The remaining distance is 107 implementations for breadth or 238 for tested scope. See the individual evidence before relying on a specific operation.

## By engineering area

| Group | Tested | Limited | Gap | Total |
|---|---:|---:|---:|---:|
| Automation | 21 | 25 | 32 | 78 |
| EM | 23 | 19 | 53 | 95 |
| Geometry | 6 | 13 | 27 | 46 |
| Other | 1 | 1 | 3 | 5 |
| PI | 33 | 16 | 8 | 57 |
| SI | 49 | 22 | 12 | 83 |
| Thermal | 28 | 20 | 4 | 52 |
| Verification | 20 | 15 | 14 | 49 |

## By product family

| Group | Tested | Limited | Gap | Total |
|---|---:|---:|---:|---:|
| Ansys | 104 | 45 | 82 | 231 |
| Celsius | 49 | 40 | 32 | 121 |
| HyperLynx | 53 | 55 | 25 | 133 |
| PyAnsys | 12 | 11 | 23 | 46 |

Vendor rows overlap. Each counts distinct jobs mapped to that vendor, including jobs shared with others. Status is for OpenEMLab's normalized job. A source's specific extra requirements can exceed the normalized job. Vendor coverage does not imply interchangeable solvers.

## How to read the comparison

* **Tested** means the stated engineering operation runs for the supported inputs and has related regression evidence. These tests do not establish vendor parity, standard compliance, hardware correlation or performance at scale.
* **Limited** means there is a narrower implementation, an experimental model or a partial workflow. The scope column names the limitation and the next work.
* **Gap** means the workbench lacks an implemented workflow for that task. Read the corresponding source detail for the expected behavior. A dependency that could eventually implement it does not count as coverage.

The snapshot contains 536 source entries from 76 distinct URLs, checked 2026-12-13. [Siemens HyperLynx](https://www.siemens.com/en-us/products/pcb/hyperlynx/), [Cadence Celsius](https://www.cadence.com/en_US/home/tools/system-analysis/thermal-solutions/celsius-studio.html), [Ansys Electronics](https://www.ansys.com/products/electronics), [PyAEDT](https://aedt.docs.pyansys.com/version/stable/API/index.html) and [PyEDB](https://edb.docs.pyansys.com/version/stable/configuration/index.html) are the center of the review. Source links and paraphrased details accompany every row. Includes related modules and selected release notes, legacy fact sheets and version-specific product help. Some vendor pages require sign-in or redirect.

The unit is a distinct user task, not a menu command, patent, protocol version or license entitlement. We combined equivalent functions across sources while retaining separate rows when the method, input or output changes the task. For example, checking passivity and enforcing it are different operations. The matrix covers publicly documented electronics and adjacent workflows reviewed for this project. It cannot certify every feature across all releases, customer-only manuals, API methods or unrelated Ansys products. An absent vendor tag means no source was mapped here and does not establish that the vendor lacks a feature.

Run `python docs/catalog/build.py` from the project root to regenerate both outputs. The five source JSON files are ordered registries. [assessment.py](assessment.py) records the merges, decisions and evidence links. A source record keeps its original position as its ID. Append records rather than reordering them. Review the mapping on each change.
