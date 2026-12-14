# Running OpenEMLab

Work headlessly from the repository root. On this Windows checkout use
`.venv\Scripts\python.exe`. Keep proprietary boards, S-parameters, settings
and results under ignored `runs/` in a fresh job directory. Leave the demo
folders for synthetic inputs. Do not upload customer data.

## Eight differential pairs to an OSFP connector

Read [the channel guide](docs/OSFP.md). For Cadence data review [Allegro interchange](docs/ALLEGRO.md) and [layout selection](docs/LAYOUT.md). Smoke test with

```powershell
.\.venv\Scripts\python.exe -m emlab osfp examples/osfp.json -o runs/check-eight
```

1. Locate the actual board or PCB network, stackup, connector model, pin map,
   baud rate and any independent reference. Identify the two reference planes
   and who models each pad, via and launch. Report missing inputs explicitly.
   Never substitute the example connector for hardware.
2. Build a new job JSON under `runs/`. Use a uniform KiCad cutout or a
   `bundle` for straight coupled geometry. For bends and breakout use qualified 3D windows or separate
   characterized sections. Keep the complete 32-port network wherever possible.
   Declare all approximations. An input extracted by Ansys limits what can be
   independently verified.
3. Map each file independently to near 1P,1N through 8P,8N then far 1P,1N
   through 8P,8N. Verify direction, unused loads and polarity against the pin map.
   Never infer a vendor's ordering from the file suffix. Use the independent
   full-channel export only in `reference`. Check the common frequency range.
4. Run `python -m emlab osfp runs/job.json -o runs/job-results` using the project
   interpreter. Inspect `ports.csv`, `summary.json`, `manifest.json` and warnings.
   Verify that `synthetic_connector` is false and a real connector is included.
   Check mesh sensitivity on geometric sections.
5. Deliver all eight lanes' IL, both RL values, PSNEXT, PSFEXT and delay at
   Nyquist, worst in-band values with frequencies, and any reference differences.
   Link the report, raw channel and comparison files. Identify missing physics,
   shared data and unresolved warnings. Avoid claims of full 3D correlation
   or compliance without independent evidence and explicit acceptance limits.
