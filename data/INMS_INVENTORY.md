# Cassini INMS inventory: Enceladus flybys E14, E17, E18, E21

Built 2026-12-13. Metadata only: no count, rate or error values were analysed, summed, plotted or summarised.
The scripts that built this file read only the header lines, the labels/format files and these columns:
`sclk, source, table_set_id, coadd_cnt, filament status (x4), velocity_comp, target, time_ca, alt_t`.
They count rows and checksum files. The pre-registration still comes before any look at the counts.

Raw files are in `data/raw/inms/` (gitignored, 1.9 GB in total: 1.77 GB of data, 133 MB of docs).
Downloads used curl/wget only, from public PDS servers with no login. Treat the files as untrusted data and read them with `python3 -I`.

## 1. What was downloaded and from where

### 1.1 Data: Level 1A count spreadsheets, whole UTC days of the flybys

Two versions of the PPI L1A dataset exist, and both were downloaded for each flyby day (24 hourly CSVs plus 24 LBLs plus 1 FMT per day per version).

| version | DOI / status | what it is |
|---|---|---|
| **CO-S-INMS-3-L1A-U-V2.0** (published 2025-06-27) | DOI 10.17189/5nmj-7540 as printed in the dataset catalog; it did not resolve at doi.org or DataCite on 2026-12-14 (V1.0 is 10.17189/1519605). **Supersedes V1.0.** | Every file is processing version **V06**, reprocessed 2019 (`PRODUCT_CREATION_TIME 2019-177`, labels 2025-05-23). Fixes LST sign, `ram_angle_t`, `clock_angle_t` and pointing gaps (filled with predict CKs). See `docs/CO-S-INMS-3-L1A-U-V2.0/ERRATA.TXT`. |
| CO-S-INMS-3-L1A-U-V1.0 (2023-01-26) | superseded | 2011/2012 days are processing **V05** (76 columns, no rate/error columns, no ram/clock angle). The 2015 day is the **old V06** that V2.0 replaced. Kept for cross-checks only. |

Use **V2.0** as the primary data. The PDS3 directory layout is different from the one first guessed. V2.0 has no `SATURN/` level, and files are grouped by month and then by day:

| flyby | date (DOY) | V2.0 base URL | V1.0 base URL |
|---|---|---|---|
| E14 | 2011-10-01 (274) | https://pds-ppi.igpp.ucla.edu/data/CO-S-INMS-3-L1A-U-V2.0/DATA/2011/274_304_OCT/274/ | https://pds-ppi.igpp.ucla.edu/data/CO-S-INMS-3-L1A-U-V1.0/DATA/SATURN/2011/274_304_OCT/274/ |
| E17 | 2012-03-27 (087) | https://pds-ppi.igpp.ucla.edu/data/CO-S-INMS-3-L1A-U-V2.0/DATA/2012/061_091_MAR/087/ | https://pds-ppi.igpp.ucla.edu/data/CO-S-INMS-3-L1A-U-V1.0/DATA/SATURN/2012/061_091_MAR/087/ |
| E18 | 2012-04-14 (105) | https://pds-ppi.igpp.ucla.edu/data/CO-S-INMS-3-L1A-U-V2.0/DATA/2012/092_121_APR/105/ | https://pds-ppi.igpp.ucla.edu/data/CO-S-INMS-3-L1A-U-V1.0/DATA/SATURN/2012/092_121_APR/105/ |
| E21 | 2015-10-28 (301) | https://pds-ppi.igpp.ucla.edu/data/CO-S-INMS-3-L1A-U-V2.0/DATA/2015/274_304_OCT/301/ | https://pds-ppi.igpp.ucla.edu/data/CO-S-INMS-3-L1A-U-V1.0/DATA/SATURN/2015/274_304_OCT/301/ |

File naming: `YYYYDDDHH_L1A_vv.CSV`, where HH is the UTC hour and vv the processing version (05 or 06). Each CSV has a detached `.LBL`, and the day folder holds the `L1A_STRUCT_vv.FMT` it points to.
Local layout: `data/raw/inms/<flyby>/<V2.0|V1.0>/<file>`.

| flyby / version | CSV files | data rows | CSV bytes | first SCLK to last SCLK (UTC) |
|---|---:|---:|---:|---|
| E14 / V2.0 | 24 | 596,632 | 253,461,374 | 2011-274T00:00:08.006 to 2011-274T23:59:13.693 |
| E14 / V1.0 | 24 | 596,632 | 239,184,908 | same |
| E17 / V2.0 | 24 | 563,924 | 239,639,000 | 2012-086T23:59:47.485 to 2012-087T23:59:30.128 |
| E17 / V1.0 | 24 | 563,924 | 220,084,360 | same |
| E18 / V2.0 | 24 | 564,060 | 241,112,120 | 2012-104T23:59:55.512 to 2012-105T23:59:26.671 |
| E18 / V1.0 | 24 | 563,924 | 226,921,439 | same |
| E21 / V2.0 | 24 | 575,756 | 247,765,452 | 2015-300T23:59:44.959 to 2015-301T23:59:18.378 |
| E21 / V1.0 | 24 | 575,756 | 247,787,555 | same |

Integrity: the MD5 of **all 192 CSVs matches the label `MD5_CHECKSUM`**. The row counts match the label `ROWS` for every file except two (see Gaps). Per-file sizes, row counts, label time ranges and sha256 are in Appendix A. The machine-readable version, with md5 and per-file mode counts, is `work/inms/inventory.json` (gitignored work dir).

Every hour 00 to 23 is present for all four days. The dataset catalog lists no >1 h telemetry gaps on DOY 2011-274, 2012-087, 2012-105 or 2015-301.

### 1.2 Documentation, calibration and catalog (`data/raw/inms/docs/`)

The following were mirrored for both V2.0 and V1.0 from `https://pds-ppi.igpp.ucla.edu/data/CO-S-INMS-3-L1A-U-Vx.0/`:
- `AAREADME.TXT`, `ERRATA.TXT`, `VOLDESC.CAT`, `CHECKSUMS.TXT` (V1.0 only; V2.0 has none).
- `CATALOG/`: `CO_INMS_L1A_DS.CAT` (dataset description, limitations, per-season gap notes), `CO_INMS_INST.CAT`, mission and host catalogs.
- `DOCUMENT/`:
  - `INMS_PDS_UG/INMS_PDS_UG_JUL2011.PDF` (PDS user guide)
  - `INST_PAPER/CASSINI_INMS_INST_PAPER.PDF` (Waite et al. 2004 instrument paper)
  - `VOLSIS/VOLSIS.PDF` (volume SIS)
  - `TITAN_NEUTRALS_UG`, `TITAN_ION_UG`
  - V2.0 only: `SATELLITE_OBSERVATIONS/SATELLITE_OBSERVATIONS.PDF`.
- `CALIB/2004001_CAL_01.CSV` with `.LBL` and `CAL_SUMMARY_STRUCT.FMT`. This is the calibration summary: per gas and per source (CS = closed, OS = open), sensitivity, major peak, and **fragmentation patterns** as `MASS_01..30 / REL_RESPONSE_01..30`. It covers 22 CS and 17 OS gases (H2, He, CH4, 13CH4, N2, 15N2, CO, O2, Ne, Ar, Kr, CO2, C2H2, C2H4, C2H6, C3H8, C3H4, C4H2, C6H6, HCN, C2N2, HC3N). **It has no water.**
- `EXTRAS/SOFTWARE/`: the INMS IDL analysis library (`*.pro`, **not executed**), `AnalysisGuide.pdf`, `INMS_TEST_RESULTS.PDF`, `IIS_frame_defintions.fk`, the L1A template and format (`L1A_STRUCT_05.FMT`), and `2004001_CAL_05.CSV/.LBL`. That newer CAL table adds `Sigma_Sens` and covers 41 closed-source entries, including **Water, Ammonia**, Acetonitrile, Acrylonitrile, Propanenitrile, Allene, 1,3-Butadiene and isotopes of Ar, Kr, Ne, N and C. Also `20050720-CalSummary.csv` (CR line endings, 88 lines) and `CAL_SUMMARY_01/02.FMT`.
- `INDEX/INDEX.TAB` and `INDEX.LBL` (full product index).
- Not downloaded: `BROWSE/` (pre-made count plots, skipped to keep counts unseen before pre-registration). Also the L0 packet dataset `CO-S-INMS-2-PKT-U-V1.0`, which is available but not needed because L1A holds all counter data.

The PDS Atmospheres node page (https://pds-atmospheres.nmsu.edu/data_and_services/atmospheres_data/Cassini/inst-inms.html) holds no separate INMS data products. It links back to PPI. Its own documents went to `docs/PDS_ATMOS/`:
- `INMS_SIS-a.pdf` (Software Interface Specification, 73 pp)
- `InmsAnalysisGuide-a.pdf`
- `Table_of_INMS_Satelite_Observations.csv` (flyby table with CA times, altitudes, CSN/OSI ram-angle quality grades and velocity)
- `0890074-INMS_Flight_Software_Activities_2000-2006-a.pdf`
- `Cassini_Final_Rpt_2019_Vol1_INMS.pdf`, from `.../Cassini/Cassini/Cassini_Final_RPT/Cassssini%20Final%20Rpt%202019_Vol%201%20-%20INMSsdpdf%20%5bpreview%5d.pdf`.

## 2. Closest approach

| flyby | rev / seq | CA (PDS Atmos table) | CA alt (table) | v_rel (table) | row with min abs(time_ca), V2.0 data | alt_t at that row | table_set_id near CA |
|---|---|---|---|---|---|---|---|
| E14 | 154 / S70 | 2011-274T13:52:26 | 90 km | 7.4 km/s | 2011-274T13:52:25.715 | 97.69 km | 217-1 ("S70_Encel-7.4vel-CSN-OSNB") |
| E17 | 163 / S72 | 2012-087T18:30:09 | 74 km | 7.5 km/s | 2012-087T18:30:09.026 | 73.34 km | 219-1 |
| E18 | 164 / S73 | 2012-105T14:01:37 | 74 km | 7.5 km/s | 2012-105T14:01:37.794 | 73.56 km | 220-1 |
| E21 | 224 / S91 | 2015-301T15:22:46 | 49 km | 8.5 km/s | 2015-301T15:22:42.809 | 49.21 km | 233-1 |

`time_ca` is in ms since CA. The data-derived CA is the sample with the smallest abs(time_ca), so it is accurate only to the sample cadence of about 34 ms. CA and the min-altitude rows come from geometry columns, not from counts. The ±5 min mode counts below are centred on the table CA times. E14's table altitude (90 km) differs from the data `alt_t` near CA (~97.7 km in V2.0, 98.9 km in V1.0). Use the data value or SPICE.

## 3. Field definitions (from `L1A_STRUCT_06.FMT`; V2.0, 83 columns)

Each CSV has 3 header lines (line 1 = variable names, line 2 = units, line 3 = axis labels). One data row = one integration period (IP) at one mass. A mass scan is a run of IPs (`ipnum`) set by `mass_table`.

| # | name (CSV line 1) | unit | definition |
|---:|---|---|---|
| 1 | sclk | UTC | Event time as a PDS UTC string `YYYY-DDDTHH:MM:SS.sss` (despite the name, it is not raw SCLK) |
| 2 | mjday | days | Modified Julian day at UTC midnight (V06 only) |
| 3 | uttime | ms | ms since UTC midnight |
| 4 | target | | target body name (ENCELADUS near CA) |
| 5 | time_ca | ms | time since closest approach |
| 6-8 | targ_pos_x/y/z | km | target position in the IAU Saturn frame (only within ±1 h of CA) |
| 9 | **source** | | **ion source: `osi` open source ion, `csn` closed source neutral, `osnb` open source neutral beam, `osnt` open source neutral thermal** |
| 10 | data_reliability | | not implemented in V06 |
| 11 | table_set_id | | table set ID `TTTT-rrr` |
| 12 | **coadd_cnt** | | number of 31.104 ms integration periods coadded (1 = none, 255 = maximum) |
| 13-16 | osp_fil_1 / oss_fil_2 / csp_fil_3 / css_fil_4 _status | | filament status: Off, Low-EV (25/27 eV) or High-EV (70/71 eV). Fil 1-2 = open source, fil 3-4 = closed source |
| 17-25 | seq_table, cyc_num, cyc_table, scan_num, trap_table, sw_table, mass_table, focus_table, da_table | | instrument command-table indices (sequence, cycle, scan, trap, switching, mass, focus, D/A = multiplier and threshold) |
| 26 | velocity_comp | km/s | velocity compensation used for lens and deflector voltages |
| 27 | ipnum | | integration period number within the scan |
| 28 | **mass_per_charge** (FMT name MASS) | Da/z (AMU/Z) | **mass channel** for this IP |
| 29-43 | os_lens1-4, qp_lens1-4, qp_bias, ion_defl1-4, top_plate | V | lens, quadrupole and deflector voltages |
| 43 | p_energy | eV | particle energy |
| 44 | **alt_t** | km | **altitude above target** (within ±1 h of CA) |
| 45-47 | view_dir_t_x/y/z | | INMS aperture normal, unit vector, target IAU frame |
| 48 | ram_angle_t | deg | angle between S/C velocity (target frame) and aperture normal (V06; **corrected in V2.0**) |
| 49 | clock_angle_t | deg | velocity projected on the S/C Y-Z plane, from -Y toward +Z (V06; **corrected in V2.0**) |
| 50-52 | sc_pos_t_x/y/z | km | S/C position, target IAU frame |
| 53-55 | **sc_vel_t_x/y/z** | km/s | **S/C velocity relative to target**, target IAU frame |
| 56-58 | sc_vel_t_scx/scy/scz | km/s | S/C velocity relative to target, S/C frame |
| 59-61 | lst_t, sza_t, ss_long_t | hr, deg, deg | sub-S/C local solar time, SZA, sub-solar W longitude on the target |
| 62 | distance_s | km | distance from Saturn centre |
| 63-71 | view_dir_s_*, sc_pos_s_*, sc_vel_s_* | -, km, km/s | same quantities in the Saturn IAU frame |
| 72-74 | lst_s, sza_s, ss_long_s | | Saturn sub-S/C LST, SZA, sub-solar longitude |
| 75-77 | sc_att_angle_ra/dec/tw | rad | S/C z-axis RA, Dec, twist |
| 78 | c1rate | 1/s | high-sensitivity count rate = C1COUNTS / t, with t = 0.031104 s × coadd_cnt (the FMT text says "C2COUNTS/t", a typo in the archive) |
| 79 | c1error | 1/s | (1/t)·sqrt(C1COUNTS) |
| 80 | c2rate | 1/s | low-sensitivity count rate = C2COUNTS / t |
| 81 | c2error | 1/s | (1/t)·sqrt(C2COUNTS) |
| 82 | **c1counts** | | **raw high-sensitivity counter counts** |
| 83 | **c2counts** | | **raw low-sensitivity counter counts** |

"Counts" vs "corrected": L1A holds only raw counter sums (c1counts, c2counts) and the derived rates and Poisson errors (c1rate, c1error, c2rate, c2error in V06). No dead-time, background, sensitivity or density correction is applied. The catalog says the data are "minimally processed". Sampling is a 31 ms integration on a 34 ms cadence. Turning counts into densities needs the CAL tables plus Teolis et al. (2015, SSR 190:47) sensitivity and ram corrections.

Format differences: V05 (V1.0, 2011/2012) has 76 columns. Relative to V06 it lacks `mjday`, `ram_angle_t`, `clock_angle_t`, `c1rate`, `c1error`, `c2rate` and `c2error`. All other names and order are the same. V1.0's 2015 `L1A_STRUCT_06.FMT` differs from V2.0's only in the clock-angle description (-Z corrected to -Y).

## 4. Instrument modes in each flyby window (row counts by label/mode columns only)

Rows were counted within ±5 min of the table CA (V2.0; V1.0 is identical for all of these columns).

| flyby | ±5 min rows by `source` | filament status (fil1/fil2/fil3/fil4) | coadd_cnt | velocity_comp | whole-day rows by `source` |
|---|---|---|---|---|---|
| E14 | **csn 17,661 (CSN only)** | Off/Off/High-EV/Off | 1 | 7.5 | osi 216,852; csn 379,780 |
| E17 | **csn 17,661 (CSN only)** | Off/Off/High-EV/Off | 1 | 7.5 | osi 222,564; csn 341,360 |
| E18 | **csn 17,660 (CSN only)** | Off/Off/High-EV/Off | 1 | 7.5 | osi 206,856; csn 357,204 |
| E21 | **csn 7,084; osnb 6,972; osi 3,400** | High-EV/Off/High-EV/Off for 10,576 rows; Off/Off/High-EV/Off for 6,880 | 1 | 8.5 for 13,852 rows; 16.5-29.0 in 68-row steps (7 × 68 rows, a velocity-stepped scan); blank for 3,128 | osi 158,100; osnb 212,296; csn 205,360 |

Notes:
- E14, E17 and E18 near CA are pure closed-source neutral, single filament (fil 3, 70 eV), no coadding. OSI appears only away from CA. There are no OSNB or OSNT rows anywhere on those days, even though the E14 table-set name mentions "CSN-OSNB".
- E21 (the deep 49 km pass) interleaves CSN, OSNB and OSI near CA, with the open-source filament on. No OSNT on any of the four days.
- Mass channels and scan composition (`mass_table`, `mass_per_charge` sets) were not tabulated, to stay clear of the data. They can be read from the command-table columns without touching counts if the pre-registration wants them.

## 5. Gaps, quirks and cautions

1. **V1.0 E18 label/data mismatch.** `201210514_L1A_05.CSV` and `201210515_L1A_05.CSV` each hold 105,672 rows, but their labels say `ROWS = 105740` (68 rows = one scan short). Both files' MD5 matches the label, so this is how the archive is, not a bad download. V2.0 has 105,740 rows in both, so the E18 day totals differ by 136 CSN rows. Use V2.0.
2. E21 in V1.0 is the old, superseded V06 (wrong `ram_angle_t` and `clock_angle_t`, possible pointing gaps). Use V2.0.
3. Target-relative geometry columns (alt_t, sc_vel_t_*, ram_angle_t, ...) are filled only within ±1 h of CA.
4. `velocity_comp` is blank for 3,128 rows in the E21 ±5 min window.
5. V2.0 ERRATA says a new calibration file "will be provided ... once cleared by the INMS team". It was not in the archive as of this download.
6. No fragmentation patterns in the PDS CAL tables for several plume species of interest: H2S, CH3OH, H2CO, PH3, HCOOH, C2H5OH, NH3 (open source), water (open source). Those would need NIST/external library spectra or the Waite et al. 2017 / Magee and Waite supplementary data. Nothing external was fetched.
7. The dataset says to use low-altitude Titan data with caution because of thruster contamination. No equivalent Enceladus note was found in the catalog.
8. Label `TARGET_NAME` is `SATURN` for most hours. It is `ENCELADUS` or a set `{...}` (e.g. Saturn inner magnetosphere plus Enceladus) only for the hours around CA. The row-level `target` column is `ENCELADUS` for every row in the ±5 min windows. The non-CA hours are useful as an out-of-plume background, but check `target` and `alt_t`.

## 6. How to parse

The reader below was tested with the project venv (`.venv/bin/python -I`, pandas 3.1.2). It works for V05 and V06 files. A full 105k-row hourly file peaks at about 300 MB RSS. To stay under the 0.5 GB guard, pass `usecols` and keep `chunksize`.

```python
# work/inms/read_l1a.py  -- run with: .venv/bin/python -I work/inms/read_l1a.py <file.CSV>
import sys
import pandas as pd

def read_l1a(path, chunksize=200_000, usecols=None):
    """Load one INMS L1A CSV (V05 or V06). Line 1 = variable names, line 2 = units,
    line 3 = axis labels; data start on line 4. Uses line-1 names as columns."""
    names = pd.read_csv(path, nrows=0).columns.str.strip().str.lower().tolist()
    it = pd.read_csv(path, skiprows=3, header=None, names=names, usecols=usecols,
                     skipinitialspace=True, chunksize=chunksize, low_memory=False)
    return pd.concat(it, ignore_index=True)

if __name__ == "__main__":
    df = read_l1a(sys.argv[1])
    print(len(df), "rows;", len(df.columns), "columns")
    print(list(df.columns))
```

Verified outputs (row counts and column names only):
- `E14/V2.0/201127413_L1A_06.CSV`: 105,536 rows, 83 columns. Columns: `sclk, mjday, uttime, target, time_ca, targ_pos_x, targ_pos_y, targ_pos_z, source, data_reliability, table_set_id, coadd_cnt, osp_fil_1_status, oss_fil_2_status, csp_fil_3_status, css_fil_4_status, seq_table, cyc_num, cyc_table, scan_num, trap_table, sw_table, mass_table, focus_table, da_table, velocity_comp, ipnum, mass_per_charge, os_lens2, os_lens1, os_lens4, os_lens3, qp_lens2, qp_lens1, qp_lens4, qp_lens3, qp_bias, ion_defl2, ion_defl1, ion_defl4, ion_defl3, top_plate, p_energy, alt_t, view_dir_t_x, view_dir_t_y, view_dir_t_z, ram_angle_t, clock_angle_t, sc_pos_t_x, sc_pos_t_y, sc_pos_t_z, sc_vel_t_x, sc_vel_t_y, sc_vel_t_z, sc_vel_t_scx, sc_vel_t_scy, sc_vel_t_scz, lst_t, sza_t, ss_long_t, distance_s, view_dir_s_x, view_dir_s_y, view_dir_s_z, sc_pos_s_x, sc_pos_s_y, sc_pos_s_z, sc_vel_s_x, sc_vel_s_y, sc_vel_s_z, lst_s, sza_s, ss_long_s, sc_att_angle_ra, sc_att_angle_dec, sc_att_angle_tw, c1rate, c1error, c2rate, c2error, c1counts, c2counts`
- `E21/V2.0/201530115_L1A_06.CSV`: 105,604 rows, 83 columns.
- `E14/V1.0/201127413_L1A_05.CSV`: 105,536 rows, 76 columns (V05 set).

Time parsing: `pd.to_datetime(df.sclk, format="%Y-%jT%H:%M:%S.%f")`. Note that `mass_per_charge` is the CSV name of the FMT field `MASS`.

Supporting scripts (gitignored `work/inms/`):
- `inventory.py`: metadata-only scan; never reads the count, rate or error columns.
- `fetch_one.sh`: downloader.
- `urls.txt`: every data URL.
- `inventory.json`, `docs_hash.tsv`.

## Appendix A. Per-file table (data)

Paths are relative to `data/raw/inms/`. Source URL = base + file name, with base per flyby/version listed in section 1. Time range = label START_TIME to STOP_TIME. MD5 = verified against the label MD5_CHECKSUM (all 192 CSVs match).


### E14 / V2.0  (base `https://pds-ppi.igpp.ucla.edu/data/CO-S-INMS-3-L1A-U-V2.0/DATA/2011/274_304_OCT/274/`)

| file | bytes | rows | time range (UTC, label) | sha256 |
|---|---:|---:|---|---|
| E14/V2.0/201127400_L1A_06.CSV | 2558331 | 7072 | 2011-274T00:00:24 to 2011-274T01:00:01 | `4fb02ba7e1508fbc0da910251c806ce7fa9acc813ddfc6245793b5848acfc8c1` |
| E14/V2.0/201127400_L1A_06.LBL | 2328 |  |  | `6eb9bbd07b9383b8b3323b0bd5e1aeda324be39f61e42925ed4d919844240224` |
| E14/V2.0/201127401_L1A_06.CSV | 2526229 | 6936 | 2011-274T01:00:34 to 2011-274T01:59:34 | `996be0415fa8965476ca2783b49d65c73985cfc6fa7c21739e6167fabb458012` |
| E14/V2.0/201127401_L1A_06.LBL | 2262 |  |  | `16ea1ca42df81e2fbd49856ac27b8b687622dd8ea61b4c34cc08e59fbb7ddb59` |
| E14/V2.0/201127402_L1A_06.CSV | 2622213 | 7072 | 2011-274T02:00:07 to 2011-274T02:59:44 | `366acc9c4675434f2301d6fb9793e18afd290c6e6289de45495f73f4466d9505` |
| E14/V2.0/201127402_L1A_06.LBL | 2262 |  |  | `ed90de91a2ab8fc3cbfec86f793a7d49ed791aff52dd35deb9af06d7ee001db0` |
| E14/V2.0/201127403_L1A_06.CSV | 2609037 | 7072 | 2011-274T03:00:17 to 2011-274T03:59:54 | `634d293951612a8664df395a2058c91f523ff9f3504d10ac1916cb917cc87780` |
| E14/V2.0/201127403_L1A_06.LBL | 2262 |  |  | `4c1f90a5610b7ab8d10969cff103ce0863cdd9b8591855daa888d240313c556a` |
| E14/V2.0/201127404_L1A_06.CSV | 2589277 | 7004 | 2011-274T04:00:27 to 2011-274T04:59:29 | `13eec6f607ca2c49f67c12f6c492bca941674fcb47910225a5dae492167f43ff` |
| E14/V2.0/201127404_L1A_06.LBL | 2262 |  |  | `98e84055d214f833893cccdf314f8c82718c689ab7a8972497e3cfb2c0852f7c` |
| E14/V2.0/201127405_L1A_06.CSV | 2608710 | 7072 | 2011-274T05:00:02 to 2011-274T05:59:39 | `4f9c5361538b1795dc22d85f3b860365cf6183cf53145301b744cd2266648df1` |
| E14/V2.0/201127405_L1A_06.LBL | 2262 |  |  | `3ff8e5a46fe106fe7519d6501cd488d8070742c8db3f401fb8c18b2c52e4604a` |
| E14/V2.0/201127406_L1A_06.CSV | 2603435 | 7072 | 2011-274T06:00:12 to 2011-274T06:59:49 | `115daf1119935f8ae2556ea175a1572ddcf57509f59b379e16726d457a8708f7` |
| E14/V2.0/201127406_L1A_06.LBL | 2262 |  |  | `c6cc90ca93f125f6e1a161b866ab099c8ac9c67fb826eea35e31c77c2cc8058f` |
| E14/V2.0/201127407_L1A_06.CSV | 2610414 | 7072 | 2011-274T07:00:22 to 2011-274T07:59:59 | `a390d8888d8cd705be70d6396180dbdeca5c68cc6e56db6717b4ee362fa953a4` |
| E14/V2.0/201127407_L1A_06.LBL | 2262 |  |  | `0914e09ceba0f98c8541f67e000fc48e2357fef3c0aef6a5a813dd8fc234e224` |
| E14/V2.0/201127408_L1A_06.CSV | 2587754 | 7004 | 2011-274T08:00:32 to 2011-274T08:59:35 | `d279188d91b7a740c8d0fc5a02885a9efa1bd520287de5e0baede72f59b2c4cc` |
| E14/V2.0/201127408_L1A_06.LBL | 2262 |  |  | `1e6c16926252825da2ddc04315319a8958293581a348056277881aa0b9d58ccb` |
| E14/V2.0/201127409_L1A_06.CSV | 2617928 | 7072 | 2011-274T09:00:07 to 2011-274T09:59:45 | `73b30fb1347b5d47cb1e38e811883cc8d46e35fd6f63822c67d4c34e44024c6d` |
| E14/V2.0/201127409_L1A_06.LBL | 2262 |  |  | `1dbcae328c3f973414695a15ffab954a96042fa656b928b2305207ce2d45b7c1` |
| E14/V2.0/201127410_L1A_06.CSV | 2623763 | 7072 | 2011-274T10:00:17 to 2011-274T10:59:55 | `50c7f7e39b491c362fe9388c2c7a805777eba9ee9fa78eb1d53e9cda0871f8b7` |
| E14/V2.0/201127410_L1A_06.LBL | 2262 |  |  | `61367f894494fddf1ea61f995c4c2b4f51ad1584bb94a6e6d4b4433f047a3b14` |
| E14/V2.0/201127411_L1A_06.CSV | 7036975 | 19244 | 2011-274T11:00:27 to 2011-274T12:00:00 | `2f8ad37ded841455939963b20cc57f2d5074573ed88b951c8e06a0f1768891f5` |
| E14/V2.0/201127411_L1A_06.LBL | 2264 |  |  | `a1d28845da676407a2a109ad48c64ef2b0ee7771f7078a8164075ea27931a109` |
| E14/V2.0/201127412_L1A_06.CSV | 40831877 | 105808 | 2011-274T12:00:00 to 2011-274T13:00:01 | `557242901fd7deeb28633b14579026dc3e33ee382de5ac5e1f881d9383ef24ea` |
| E14/V2.0/201127412_L1A_06.LBL | 2269 |  |  | `34b4a6955781280843a63e911ec99f7b5a8deaa49fa2e4e70aa51cf7bd0d0674` |
| E14/V2.0/201127413_L1A_06.CSV | 55031617 | 105536 | 2011-274T13:00:01 to 2011-274T14:00:01 | `94268b518ae6ff3ab2c3cae3786a45b98367f4bd36033d1f0bdb51c10afbb30b` |
| E14/V2.0/201127413_L1A_06.LBL | 2269 |  |  | `7452e9a5d8262e9c60e5cbe52b8d9b6f2ee74d28b654f098f62dd1004ae05f74` |
| E14/V2.0/201127414_L1A_06.CSV | 53230086 | 105672 | 2011-274T14:00:01 to 2011-274T15:00:00 | `2bf517da91a6ff24c6c1fa74a7be02f8c8f2614d1644ac8c3f0054dae71c5881` |
| E14/V2.0/201127414_L1A_06.LBL | 2269 |  |  | `12559b1e832ddf9f8dd32e304b59c83a71f6f6fcf2a8fc08809760674ab653b5` |
| E14/V2.0/201127415_L1A_06.CSV | 39959610 | 105808 | 2011-274T15:00:00 to 2011-274T16:00:01 | `3acaa349397ba3c977bb36419835b3b4487ae4fbe08b6dbee61a4d149d49baab` |
| E14/V2.0/201127415_L1A_06.LBL | 2266 |  |  | `f166c05b64d1ab3fb8adda60179321a826cffdb09e184ca0182bf0c03a2f071e` |
| E14/V2.0/201127416_L1A_06.CSV | 10433237 | 27676 | 2011-274T16:00:01 to 2011-274T16:59:29 | `3e69eb7d676b83ab50e1799a1f315cf87082b046df2bf72f419793fc5a0fa0bf` |
| E14/V2.0/201127416_L1A_06.LBL | 2264 |  |  | `3e2724029c3a53ccf05e109ca1905ca439bcb97c2e7b7a83950fa9b61edd09ad` |
| E14/V2.0/201127417_L1A_06.CSV | 2693501 | 7072 | 2011-274T17:00:01 to 2011-274T17:59:39 | `8b895c78737a9b02f343628c15ecba28143be9c9ba125fd637541e2370e0b228` |
| E14/V2.0/201127417_L1A_06.LBL | 2262 |  |  | `0b760852b24d4c39889a82d7cc3de149a6c70c6e9d55307a4bad63b66bc9ff8e` |
| E14/V2.0/201127418_L1A_06.CSV | 2673842 | 7072 | 2011-274T18:00:11 to 2011-274T18:59:49 | `2324e28f4c7bef4042dc27dbee9332e5565ae992452b9090dbb70cca4fc9dede` |
| E14/V2.0/201127418_L1A_06.LBL | 2262 |  |  | `bc60a3f2b8b181b39a4b0f5939762888511fbd889892292c82cc7dac8ba36870` |
| E14/V2.0/201127419_L1A_06.CSV | 2634084 | 7072 | 2011-274T19:00:21 to 2011-274T19:59:59 | `258e00ec584dc23bf3d3a1b75d8ea862b714fd24729523f78f9fe321aacb3a29` |
| E14/V2.0/201127419_L1A_06.LBL | 2262 |  |  | `6b0d65e026d711e715b4f4f259f720f479ca668497882a245283729f83076bf2` |
| E14/V2.0/201127420_L1A_06.CSV | 2595370 | 7004 | 2011-274T20:00:31 to 2011-274T20:59:34 | `055b95881206a8663c2cb353a4f33803c89433f960d02ec4e930062ff99b93f3` |
| E14/V2.0/201127420_L1A_06.LBL | 2262 |  |  | `49ed5c52f7da9a3dc07a2c163039b3df4ab8c9be563143f1a235d5aeb45ec8de` |
| E14/V2.0/201127421_L1A_06.CSV | 2607769 | 7072 | 2011-274T21:00:07 to 2011-274T21:59:44 | `57e4b3a46aa087bb32216abd88897695ff0f0b1183b9eb8ec12f0970b12680ff` |
| E14/V2.0/201127421_L1A_06.LBL | 2262 |  |  | `1222345c62ad10639a1cd2ff35190759838b0961d5989b0fcbbc9ef347d603c8` |
| E14/V2.0/201127422_L1A_06.CSV | 2591239 | 7072 | 2011-274T22:00:17 to 2011-274T22:59:54 | `4f7c60e1f2ccbae3a26050eab4d074ea318c8004e145f044a70a57aa6d1afc6d` |
| E14/V2.0/201127422_L1A_06.LBL | 2262 |  |  | `14f90dde629131dc6b424b99897625f1287ab997bb5e076883a9c4f75d035db5` |
| E14/V2.0/201127423_L1A_06.CSV | 2585076 | 7004 | 2011-274T23:00:27 to 2011-274T23:59:29 | `bdb4c8cca26964ef63f16ebcfb746ef7dd5a3a16c975478813cde2ffd4031fc7` |
| E14/V2.0/201127423_L1A_06.LBL | 2262 |  |  | `7c5ac1fbfbfc17640fac8a60cc3e1113edf5a0207fc0f290383046aa0afe8ccc` |
| E14/V2.0/L1A_STRUCT_06.FMT | 34115 |  | format file | `d1ba06adb6ee099cd9e8a46dce4eed64160f8f64ca50eb68a902d15f25b4ad29` |

### E14 / V1.0  (base `https://pds-ppi.igpp.ucla.edu/data/CO-S-INMS-3-L1A-U-V1.0/DATA/SATURN/2011/274_304_OCT/274/`)

| file | bytes | rows | time range (UTC, label) | sha256 |
|---|---:|---:|---|---|
| E14/V1.0/201127400_L1A_05.CSV | 2429130 | 7072 | 2011-10-01T00:00:24.000Z to 2011-10-01T01:00:01.000Z | `07a3b86a7d09b5d12e39260c23f5b4b27a7266b63fdff50b4cc9fa8ad1bc85bd` |
| E14/V1.0/201127400_L1A_05.LBL | 2291 |  |  | `cacada3f5465dd69449c47e6ec0bf65389f6d9a06851be0ec053850a0d50cea9` |
| E14/V1.0/201127401_L1A_05.CSV | 2399236 | 6936 | 2011-10-01T01:00:34.000Z to 2011-10-01T01:59:34.000Z | `6d0353f65660b2b9c6d984b1f6ef70e2ad2aa7bc333ea4bd79ee156c9f4cab29` |
| E14/V1.0/201127401_L1A_05.LBL | 2225 |  |  | `f1763becd3b052b23582f21aad6c020000b3c8ee965aae5fd95db2aeddb65ebd` |
| E14/V1.0/201127402_L1A_05.CSV | 2488841 | 7072 | 2011-10-01T02:00:07.000Z to 2011-10-01T02:59:44.000Z | `2ffd74a30cb494707f5f15b619a887d1307b19a3c8853d86b60512cbf6c0d96a` |
| E14/V1.0/201127402_L1A_05.LBL | 2225 |  |  | `42e21eb97dff15552868a30b75ea034fb1596432c793f40cff8a95d865934e17` |
| E14/V1.0/201127403_L1A_05.CSV | 2475657 | 7072 | 2011-10-01T03:00:17.000Z to 2011-10-01T03:59:54.000Z | `1845f378e5a396723de594a37d378ad061816fa0f93d78a96cf50e813730ed4b` |
| E14/V1.0/201127403_L1A_05.LBL | 2225 |  |  | `e469b4a66e25fd5b1c96485465424d2763822765ebeb6c63732ab232c56b6496` |
| E14/V1.0/201127404_L1A_05.CSV | 2455967 | 7004 | 2011-10-01T04:00:27.000Z to 2011-10-01T04:59:29.000Z | `bfafb492406682a43bc35151a1a7215402ffc3101bc1f804d5ad280bb33badb2` |
| E14/V1.0/201127404_L1A_05.LBL | 2225 |  |  | `ac083f9259ed5fc79a35ab78fe4519ca8f253cf52f28554c0fbc6aa620871af2` |
| E14/V1.0/201127405_L1A_05.CSV | 2473810 | 7072 | 2011-10-01T05:00:02.000Z to 2011-10-01T05:59:39.000Z | `bd096241fae35c68a9d54c995e6aa315fcfb4b92be85c4d5f9a8e301e5980d61` |
| E14/V1.0/201127405_L1A_05.LBL | 2225 |  |  | `bd87a01bc0651a906424db9cca277660f22aae918189371ae0e3f6aa7ac17600` |
| E14/V1.0/201127406_L1A_05.CSV | 2467394 | 7072 | 2011-10-01T06:00:12.000Z to 2011-10-01T06:59:49.000Z | `9077511cdf2d6b47e8a3f18891cfc7c3b88cac4413a8849c6167d6b2b8dafd21` |
| E14/V1.0/201127406_L1A_05.LBL | 2225 |  |  | `657ebbd301083c5f314b8141043445eb1a95f14a837005ded4e8616f5d025dd5` |
| E14/V1.0/201127407_L1A_05.CSV | 2474727 | 7072 | 2011-10-01T07:00:22.000Z to 2011-10-01T07:59:59.000Z | `dacf310d46e1e62ae83807139b398914f153d87e45a4d9b5970f7a17acf02090` |
| E14/V1.0/201127407_L1A_05.LBL | 2225 |  |  | `eb74b3b28f91904bc01e45f0e544cbf966a1d7f3162837ac01f4b4a9f77d5ab2` |
| E14/V1.0/201127408_L1A_05.CSV | 2452259 | 7004 | 2011-10-01T08:00:32.000Z to 2011-10-01T08:59:35.000Z | `b8fbec661a839b388bd7d7744a722af2cd650ccc046441b4ff73e99179d77191` |
| E14/V1.0/201127408_L1A_05.LBL | 2225 |  |  | `d293d484600a98c69c861e3de5e5b8a6ca7403912b730ba55163367fc3bd73f0` |
| E14/V1.0/201127409_L1A_05.CSV | 2481658 | 7072 | 2011-10-01T09:00:07.000Z to 2011-10-01T09:59:45.000Z | `eeb3edcb722c7508093bac58fe21d0da763a7f3102d3812fac4baaf9b47e9c9d` |
| E14/V1.0/201127409_L1A_05.LBL | 2225 |  |  | `345af3c6949756ac93d5ea8d617f446bab912ccfecad7cff124039f9a5e7dade` |
| E14/V1.0/201127410_L1A_05.CSV | 2485928 | 7072 | 2011-10-01T10:00:17.000Z to 2011-10-01T10:59:55.000Z | `46247917505e276bae21aa0abc087e18738117ee5b9a564bb8a420e5f3c102d7` |
| E14/V1.0/201127410_L1A_05.LBL | 2225 |  |  | `719a2f5078c8068bcd36ce521022e23eb2dd351ac040213198a71c51c9600cd2` |
| E14/V1.0/201127411_L1A_05.CSV | 6695547 | 19244 | 2011-10-01T11:00:27.000Z to 2011-10-01T12:00:00.000Z | `a4500ae7db5da7e757ca05b1a8ac52761dddf7e10fbdf5dddbb44e3f78e3f58c` |
| E14/V1.0/201127411_L1A_05.LBL | 2227 |  |  | `b246f074a593db6cf5ff60d4193644fc05df317adec7f64f6c3a1eec43ab9457` |
| E14/V1.0/201127412_L1A_05.CSV | 38896137 | 105808 | 2011-10-01T12:00:00.000Z to 2011-10-01T13:00:01.000Z | `7393ab0fc1f3b8987d353fd09511df2a48aee81e6603e97ff6ff9403a099fe3a` |
| E14/V1.0/201127412_L1A_05.LBL | 2229 |  |  | `aac7682349c3dd4a9dc6bf3746bc2ac32bb7581b84c24c0c564f15227795c81f` |
| E14/V1.0/201127413_L1A_05.CSV | 52018846 | 105536 | 2011-10-01T13:00:01.000Z to 2011-10-01T14:00:01.000Z | `875bdc614a0997a78a1447ec6a3de936014e78ef52c914cd153efabfc99b848f` |
| E14/V1.0/201127413_L1A_05.LBL | 2244 |  |  | `61a1bd41a38b50832900899efb0dc18fd77343b7e31831780dac52f01ca5a75b` |
| E14/V1.0/201127414_L1A_05.CSV | 50198490 | 105672 | 2011-10-01T14:00:01.000Z to 2011-10-01T15:00:00.000Z | `0d269892ddd794c0d613d3b7b690a9bb6aaa02269a246d5cc12acc78811dbf0a` |
| E14/V1.0/201127414_L1A_05.LBL | 2229 |  |  | `03ce9246eb84dbdc507baf474359b8b5090dc75ec3b1b849d3275abe9443be2e` |
| E14/V1.0/201127415_L1A_05.CSV | 37393426 | 105808 | 2011-10-01T15:00:00.000Z to 2011-10-01T16:00:01.000Z | `a5661f7c4e99c75090ee9475ff4b256b9bb57a22fa5a7096cffdbe66604b71f3` |
| E14/V1.0/201127415_L1A_05.LBL | 2229 |  |  | `2c768669554b93c1a951a261d810b83ae60b1d0b6d8d39735051aefa7bf105c4` |
| E14/V1.0/201127416_L1A_05.CSV | 9695518 | 27676 | 2011-10-01T16:00:01.000Z to 2011-10-01T16:59:29.000Z | `569dcf6457fa4dbbf7c4953666cd05c59e3545a10c228930d9b33760b1f19203` |
| E14/V1.0/201127416_L1A_05.LBL | 2227 |  |  | `3db7e94b2ed080c78bd5c04ed773a56c4f3e35bdb08cbc7cfb6a777b43f3b2bf` |
| E14/V1.0/201127417_L1A_05.CSV | 2481359 | 7072 | 2011-10-01T17:00:01.000Z to 2011-10-01T17:59:39.000Z | `e8d375581e77d5cb89a2a33b09995068a44b831941ce6f8144bac5c98ba51a34` |
| E14/V1.0/201127417_L1A_05.LBL | 2225 |  |  | `2028487a4f912134d9c6543f7362f6f6ef14b6c0d1d81ef0ad1f00c24ca32973` |
| E14/V1.0/201127418_L1A_05.CSV | 2464285 | 7072 | 2011-10-01T18:00:11.000Z to 2011-10-01T18:59:49.000Z | `6d04af9c106eae59b12fa8579d5e5fbc1f01dd497195be8ace1c29f2b7a45a76` |
| E14/V1.0/201127418_L1A_05.LBL | 2225 |  |  | `605f2f78f55f85826b2fa3417117c493f3ac8854d953eb066c803667d4d26c92` |
| E14/V1.0/201127419_L1A_05.CSV | 2454621 | 7072 | 2011-10-01T19:00:21.000Z to 2011-10-01T19:59:59.000Z | `1e1ab9e61e2c3b0b4084e6573007ec439fd1e2cfe3eed0f9521606de568123c4` |
| E14/V1.0/201127419_L1A_05.LBL | 2225 |  |  | `36a64a6a1313c9b729e47db8ed1828c6b6b1a9e2216ebed405743cc81b2c68e2` |
| E14/V1.0/201127420_L1A_05.CSV | 2439663 | 7004 | 2011-10-01T20:00:31.000Z to 2011-10-01T20:59:34.000Z | `70016dfdc0b10bec67316bcecd60ad1dac5cc2e5fee5f3f3a4be9e2dfeabb5a2` |
| E14/V1.0/201127420_L1A_05.LBL | 2225 |  |  | `78b855c5608e1aa6f33116fc022f471bccf0c085f95577cfa84e9cffbe828335` |
| E14/V1.0/201127421_L1A_05.CSV | 2462142 | 7072 | 2011-10-01T21:00:07.000Z to 2011-10-01T21:59:44.000Z | `508fc649fc9404ad65b1fae644f307b3c3abd4e81701d40c24c9c4a84b512bcd` |
| E14/V1.0/201127421_L1A_05.LBL | 2225 |  |  | `27b978a50a3d7bb2af1fd4ecc95113aab17efd7094c9a2bce6ddb42dbb4fc63d` |
| E14/V1.0/201127422_L1A_05.CSV | 2451929 | 7072 | 2011-10-01T22:00:17.000Z to 2011-10-01T22:59:54.000Z | `0954e604432bd5a1c4184f6b10019eb65be1911f27542ebbf4500d62f5e4fc73` |
| E14/V1.0/201127422_L1A_05.LBL | 2225 |  |  | `c13baf969c57218c93b0f45898a5492356d8c4b2c12226c144699804d7524e74` |
| E14/V1.0/201127423_L1A_05.CSV | 2448338 | 7004 | 2011-10-01T23:00:27.000Z to 2011-10-01T23:59:29.000Z | `0b6abee6916cc63550c5a2c72ad02c2b4a084dc7221ab70d2fc827dbb06bfbb6` |
| E14/V1.0/201127423_L1A_05.LBL | 2225 |  |  | `eda0cc4b77229ba7c627c6719903d798c4b5046258f8c099c866cca2b654c3ea` |
| E14/V1.0/L1A_STRUCT_05.FMT | 28992 |  | format file | `8f16dd656dd0dd5748dac92d5589b6bda8b34b705587404e653052d3aeb01ebd` |

### E17 / V2.0  (base `https://pds-ppi.igpp.ucla.edu/data/CO-S-INMS-3-L1A-U-V2.0/DATA/2012/061_091_MAR/087/`)

| file | bytes | rows | time range (UTC, label) | sha256 |
|---|---:|---:|---|---|
| E17/V2.0/201208700_L1A_06.CSV | 2554347 | 7072 | 2012-087T00:00:03 to 2012-087T00:59:41 | `e0c1447eeb93e54fa02e3c56bb2773d2dcd550c549765a3feb40e40f83511e8c` |
| E17/V2.0/201208700_L1A_06.LBL | 2257 |  |  | `bf8fc728bb4b0f05bfa10a424c27537fd6029eeba010e7f99cdffd7ac5d677c3` |
| E17/V2.0/201208701_L1A_06.CSV | 2564457 | 7072 | 2012-087T01:00:13 to 2012-087T01:59:51 | `9874b08c2536e29040342d16a265af7f65ca8ca105e5f3b6aa0fde0aad5f4c7e` |
| E17/V2.0/201208701_L1A_06.LBL | 2257 |  |  | `9b7b670e516592966adcc3f53f96bfd7069c159be3cd7e441099b630e38f6ff3` |
| E17/V2.0/201208702_L1A_06.CSV | 2565589 | 7072 | 2012-087T02:00:23 to 2012-087T03:00:01 | `0e3cdb613a9596001230a2176e99cb4fd6627a3f67969c27a165a95b02386a80` |
| E17/V2.0/201208702_L1A_06.LBL | 2257 |  |  | `f93970296c3ca747952b3955c9fa46d821c31e269660bdb0c22010a81b3b06da` |
| E17/V2.0/201208703_L1A_06.CSV | 2551790 | 7004 | 2012-087T03:00:33 to 2012-087T03:59:36 | `de759faf13dd35e661e581973c324112b0f65afd62d7f753bc4fbe7f98ed49d1` |
| E17/V2.0/201208703_L1A_06.LBL | 2257 |  |  | `afe91b5b171b0e6cc02550287631d03a0f09183a02f2276d0fbb1d77cb5e7181` |
| E17/V2.0/201208704_L1A_06.CSV | 2567862 | 7072 | 2012-087T04:00:08 to 2012-087T04:59:46 | `b5fe0ee39fe89493fc7cd7c335219aac7fcce309cdb891ffaaec12e68ff76b7b` |
| E17/V2.0/201208704_L1A_06.LBL | 2257 |  |  | `fef8a3fe3ef65764248b5091a6f47a0176944a2d3ed57d120e074f17133da1e0` |
| E17/V2.0/201208705_L1A_06.CSV | 2561250 | 7072 | 2012-087T05:00:18 to 2012-087T05:59:56 | `ca6349e884d65192b89d283cd15e2325b24f0024dba9098afd4e2992867a93f0` |
| E17/V2.0/201208705_L1A_06.LBL | 2257 |  |  | `d82ed2726503c1036c5fd6929f4c2d3b003b95fdbca773d202090494772669eb` |
| E17/V2.0/201208706_L1A_06.CSV | 2566739 | 7004 | 2012-087T06:00:28 to 2012-087T06:59:52 | `c76f0f9c627a4c8a9bb44195e4531ed6166c05e7c2a5d356a016510541911c7e` |
| E17/V2.0/201208706_L1A_06.LBL | 2257 |  |  | `22fdbf378b6f0474709e72c0746a4e4a152796820504fb921cb045eea553992e` |
| E17/V2.0/201208707_L1A_06.CSV | 2597967 | 7004 | 2012-087T07:00:24 to 2012-087T07:59:27 | `180afa0f3599e54017ed2e55fb68d282e452543983287820dec4b8dae80df820` |
| E17/V2.0/201208707_L1A_06.LBL | 2257 |  |  | `6169fbd761c6c07d20a39d5fb87bda978bf0a087b77b8f706126fbbb038aeb63` |
| E17/V2.0/201208708_L1A_06.CSV | 2624621 | 7072 | 2012-087T08:00:00 to 2012-087T08:59:37 | `556cf80d19801db927b6623f84464884cda85147201e543def0920c0981edee2` |
| E17/V2.0/201208708_L1A_06.LBL | 2257 |  |  | `9a1becf1587a89a99127f5e8221c2189454a1efb90cf4da65a5a8f4f89be76b5` |
| E17/V2.0/201208709_L1A_06.CSV | 2589177 | 7004 | 2012-087T09:00:10 to 2012-087T09:59:47 | `5a29246677e9b014dbbff0e59eebd022b2b54046e6a7d4a5f6e28ef6c8b4a1cc` |
| E17/V2.0/201208709_L1A_06.LBL | 2257 |  |  | `432bce4ca302e687490b117ecdd39358b65c6f282756ad4855c156e368162727` |
| E17/V2.0/201208710_L1A_06.CSV | 2619097 | 7072 | 2012-087T10:00:20 to 2012-087T10:59:57 | `2ca9ff4077b71c48d4e48f916817e24ae1bc3c54571e40ed8823133c511facc5` |
| E17/V2.0/201208710_L1A_06.LBL | 2257 |  |  | `0d03fcaae5045643a684c66a090bff2306e179f32ed466a51b34c6f68e9d3e22` |
| E17/V2.0/201208711_L1A_06.CSV | 2605602 | 7004 | 2012-087T11:00:30 to 2012-087T11:59:32 | `204c81394aca7cc15a153bf26b09b7ef13f79814ed0f5df65fdebbfdfbba0659` |
| E17/V2.0/201208711_L1A_06.LBL | 2257 |  |  | `18c601ece9ed7b49c6b69233ae0e8e818b770afbabd8add216ad09c84c24e82f` |
| E17/V2.0/201208712_L1A_06.CSV | 2627728 | 7072 | 2012-087T12:00:05 to 2012-087T12:59:42 | `a0e2322839456362e14a82309782a26ed6364ea409441b983b81a8818f26ffaf` |
| E17/V2.0/201208712_L1A_06.LBL | 2257 |  |  | `377532b22f5192e7a51a0515926d5df23c3674eac17a781c778c433e775d3349` |
| E17/V2.0/201208713_L1A_06.CSV | 2615498 | 7072 | 2012-087T13:00:15 to 2012-087T13:59:52 | `c503b90c154213d40810405780a4b27d0ca2f17fd215e98a78481d47d94579c7` |
| E17/V2.0/201208713_L1A_06.LBL | 2257 |  |  | `db49a26328687cfd2ad2e3eca235ec8dcdb5593353b2928084cf69d5989ca2e2` |
| E17/V2.0/201208714_L1A_06.CSV | 2599060 | 7004 | 2012-087T14:00:25 to 2012-087T14:59:28 | `24fd2ad9e92bce2d845ec788d67c2f5993d3b73a20d49e05bf75c6b3506f7cb1` |
| E17/V2.0/201208714_L1A_06.LBL | 2257 |  |  | `5fc304078225fd14f63c57a0848510597a4a124c5146f0c83e75a04a4a7c8a12` |
| E17/V2.0/201208715_L1A_06.CSV | 2620303 | 7072 | 2012-087T15:00:00 to 2012-087T15:59:38 | `d47780120d6b1bfaa9a23023f7b9592c707c5715e55b020153c432defcdb5582` |
| E17/V2.0/201208715_L1A_06.LBL | 2257 |  |  | `4efd762ffb4986eef19e68a6c876d530546b18b55bb43bb745512f7eaac58296` |
| E17/V2.0/201208716_L1A_06.CSV | 20479075 | 55964 | 2012-087T16:00:10 to 2012-087T17:00:02 | `62fd581080d7bfbc2b864ea5e25e49a2a5ac27d8410a5e8f710bd7be4d549571` |
| E17/V2.0/201208716_L1A_06.LBL | 2259 |  |  | `6244b0697f58efe6c90aa7fe403335ad85dbfa1422ff98b06a990ea8e8060369` |
| E17/V2.0/201208717_L1A_06.CSV | 46694352 | 105740 | 2012-087T17:00:02 to 2012-087T18:00:00 | `92f689822891487670d17d3e428a461abc5cc12bf2c4627d75e39e829fd1e425` |
| E17/V2.0/201208717_L1A_06.LBL | 2285 |  |  | `ea5e6cc704a5edc85c338c4f62f71515b2657d00d690ed33ce05119ca6a092c2` |
| E17/V2.0/201208718_L1A_06.CSV | 54484117 | 105672 | 2012-087T18:00:00 to 2012-087T19:00:01 | `4e56f891f305f1a3eb0c3ae0c8597da5397380543a4064238336140989aeb754` |
| E17/V2.0/201208718_L1A_06.LBL | 2264 |  |  | `aff4e8a05a8ee94294d395caad1c52212d09aad3620639a95b41378278d55a57` |
| E17/V2.0/201208719_L1A_06.CSV | 47207340 | 105808 | 2012-087T19:00:01 to 2012-087T20:00:01 | `3ed099908185d0bb079fa0fcc909e59e0b9a137fec6ce9527d332c769584e269` |
| E17/V2.0/201208719_L1A_06.LBL | 2264 |  |  | `2bb15739f2a9be5143186a7fbf86857f87c431fc5649a1c5f5bd625a609c0186` |
| E17/V2.0/201208720_L1A_06.CSV | 21351833 | 56848 | 2012-087T20:00:01 to 2012-087T20:59:51 | `41c51780671089ffe9a7b9c15b094eaa330f7d739cfb1aa8d6d2df97f319659d` |
| E17/V2.0/201208720_L1A_06.LBL | 2259 |  |  | `b04c0901a4b849c7cc7113d5549edb25ffe2bac9dd2f5e473770050ab4f974b6` |
| E17/V2.0/201208721_L1A_06.CSV | 2684542 | 7072 | 2012-087T21:00:23 to 2012-087T22:00:01 | `3b8a7774695a2f5f7e0b41b3d39fc4a2e3cbdc1fc8a370f3ad4725c6c46d30c2` |
| E17/V2.0/201208721_L1A_06.LBL | 2257 |  |  | `c2ce5a6befdc88e9da67a75237d76efb40e73b7a1efcd258d30b7b2c92be3fe7` |
| E17/V2.0/201208722_L1A_06.CSV | 2645895 | 7004 | 2012-087T22:00:33 to 2012-087T22:59:36 | `96ba24aac43c0bf461130783522435024ea667d184a0bd7ff8a6159f107af44d` |
| E17/V2.0/201208722_L1A_06.LBL | 2257 |  |  | `8fd2acbdc470f90b7faed17591ea4106aa46158a64792dd19d469c966043749b` |
| E17/V2.0/201208723_L1A_06.CSV | 2660759 | 7072 | 2012-087T23:00:08 to 2012-087T23:59:46 | `e767402dcdac36b975f453c6e7f1ee79d261ded9c147f88ac63c102e1d1e604a` |
| E17/V2.0/201208723_L1A_06.LBL | 2257 |  |  | `a5be2b25f59e7b189d70003d12c868ea1e359a7ff2be342233986fcbe53555e9` |
| E17/V2.0/L1A_STRUCT_06.FMT | 34115 |  | format file | `d1ba06adb6ee099cd9e8a46dce4eed64160f8f64ca50eb68a902d15f25b4ad29` |

### E17 / V1.0  (base `https://pds-ppi.igpp.ucla.edu/data/CO-S-INMS-3-L1A-U-V1.0/DATA/SATURN/2012/061_091_MAR/087/`)

| file | bytes | rows | time range (UTC, label) | sha256 |
|---|---:|---:|---|---|
| E17/V1.0/201208700_L1A_05.CSV | 2425971 | 7072 | 2012-03-27T00:00:03.000Z to 2012-03-27T00:59:41.000Z | `eaf163e92411b6212d9d9420699e61c20248a87875ee9407f47d02f87774ea5d` |
| E17/V1.0/201208700_L1A_05.LBL | 2307 |  |  | `b54d47268c2f561155c8d217b89a609de413d1942880c04873e743950b3dc024` |
| E17/V1.0/201208701_L1A_05.CSV | 2435825 | 7072 | 2012-03-27T01:00:13.000Z to 2012-03-27T01:59:51.000Z | `b86906f14eb2680c236b759241d8c7e4660d8b37ce7e06e32fb8b4dfe4c26799` |
| E17/V1.0/201208701_L1A_05.LBL | 2307 |  |  | `9c478e9e02564e87022d2c3634d87d53991800293bbfe8afb4b2a4fd05918fdd` |
| E17/V1.0/201208702_L1A_05.CSV | 2436984 | 7072 | 2012-03-27T02:00:23.000Z to 2012-03-27T03:00:01.000Z | `c7e627e5cf1285e2ab4988593b0e46f0528cc8dc18873b101b0840a976d31262` |
| E17/V1.0/201208702_L1A_05.LBL | 2307 |  |  | `6506dd74dce6f95a33638d49b4fb1e5a8d62272c8b5c1480598ae0af6d6af722` |
| E17/V1.0/201208703_L1A_05.CSV | 2424791 | 7004 | 2012-03-27T03:00:33.000Z to 2012-03-27T03:59:36.000Z | `8d46ca7fcd242397f33cad0bf282c1d0723d0146f9c653303ef794a6961b1bba` |
| E17/V1.0/201208703_L1A_05.LBL | 2307 |  |  | `3aa0a33d249eeeb900b89860b2d6d7d4857cfa6106c3a4bdbf6694afa40c369e` |
| E17/V1.0/201208704_L1A_05.CSV | 2439430 | 7072 | 2012-03-27T04:00:08.000Z to 2012-03-27T04:59:46.000Z | `60b26fee788870d127c7f09d6ec9fbb1a776dbc932ae6c15f6c8afa7c14dcfe8` |
| E17/V1.0/201208704_L1A_05.LBL | 2307 |  |  | `2b59034f4ee267836b2b87286b3dd325c93b3cff677477394881072101f3eff5` |
| E17/V1.0/201208705_L1A_05.CSV | 2432779 | 7072 | 2012-03-27T05:00:18.000Z to 2012-03-27T05:59:56.000Z | `b2d9be9093fc8000031cdade1bf6ab20d9920d4bb72e84fd7516b0cb587a9b45` |
| E17/V1.0/201208705_L1A_05.LBL | 2307 |  |  | `fc6f37a745e50d307b019543451fd02c15061b1c4c31b369db818fe4c36264fb` |
| E17/V1.0/201208706_L1A_05.CSV | 2437500 | 7004 | 2012-03-27T06:00:28.000Z to 2012-03-27T06:59:52.000Z | `9f53a4bdf685d01806d0b4d924a782140c0f2142bd972f8fa6cf9e75caadddc5` |
| E17/V1.0/201208706_L1A_05.LBL | 2307 |  |  | `50ddb2f9a8b5c71f9f29dda4e2918f3ba1ca15e2f67585723c47fa34a18a7ab5` |
| E17/V1.0/201208707_L1A_05.CSV | 2466814 | 7004 | 2012-03-27T07:00:24.000Z to 2012-03-27T07:59:27.000Z | `57ff5e1fbd913d920a8d920cfe40f4a96e566c4ce69dcb2a6172c6b4c9485710` |
| E17/V1.0/201208707_L1A_05.LBL | 2307 |  |  | `1fe3d14bf1112b030003f7b5bcfb827bdfd066105b36580cbcb68bea4fda5944` |
| E17/V1.0/201208708_L1A_05.CSV | 2491784 | 7072 | 2012-03-27T08:00:00.000Z to 2012-03-27T08:59:37.000Z | `50c985f229d0a9febce3bb432875f5319d74837599e6baf274ab9ddb61bf0810` |
| E17/V1.0/201208708_L1A_05.LBL | 2307 |  |  | `d76ad04f5166177725d5aabdc82846e080ad739ba51ce69990e259155ed0589c` |
| E17/V1.0/201208709_L1A_05.CSV | 2456230 | 7004 | 2012-03-27T09:00:10.000Z to 2012-03-27T09:59:47.000Z | `57148fd862251b02e838e621ff0a65b497ca89bb274ab76a95c4865829719961` |
| E17/V1.0/201208709_L1A_05.LBL | 2307 |  |  | `d18726bd5092c3733cc2f36f7d983aa7eaafbb62d1e0bf1ac77096661fdfbbf4` |
| E17/V1.0/201208710_L1A_05.CSV | 2484398 | 7072 | 2012-03-27T10:00:20.000Z to 2012-03-27T10:59:57.000Z | `e8ff74d458f2468bb26016f28b964fcf95568c0e6709c0d894d39a8b09b00bf3` |
| E17/V1.0/201208710_L1A_05.LBL | 2307 |  |  | `10dfee63a82e9ff1639d3c40add8365de0d8d52c6080a67dc65d8ca6d011d75f` |
| E17/V1.0/201208711_L1A_05.CSV | 2472214 | 7004 | 2012-03-27T11:00:30.000Z to 2012-03-27T11:59:32.000Z | `b617febbb443074f28b19c688102c405cd2c8502d605e71d732188549d712894` |
| E17/V1.0/201208711_L1A_05.LBL | 2307 |  |  | `8a72b2d57e20b4c60ea6f917008ad0ce81439577bbd1211a398328e0822c871b` |
| E17/V1.0/201208712_L1A_05.CSV | 2492283 | 7072 | 2012-03-27T12:00:05.000Z to 2012-03-27T12:59:42.000Z | `f25e3e0a236abb450ed40368a6b0b86504b1636ee9f44367490c3a6b2b90681e` |
| E17/V1.0/201208712_L1A_05.LBL | 2307 |  |  | `da2810ecf0095f8e202d4e81333036c9ae0cdccbc082b95eb3a51c061c9c993a` |
| E17/V1.0/201208713_L1A_05.CSV | 2479937 | 7072 | 2012-03-27T13:00:15.000Z to 2012-03-27T13:59:52.000Z | `3c0eb603ccd71c6b495fcdee93e58dbea01ba099cc9eb163310e25095f519e05` |
| E17/V1.0/201208713_L1A_05.LBL | 2307 |  |  | `66a608d0a574c10de2d59c255c219de99b4fa308a16df5f60fd35d22abec53fb` |
| E17/V1.0/201208714_L1A_05.CSV | 2464057 | 7004 | 2012-03-27T14:00:25.000Z to 2012-03-27T14:59:28.000Z | `906d0f2b40bb15cd8d98a9ea4895c6869e2e650c919d0914003298d748f2604b` |
| E17/V1.0/201208714_L1A_05.LBL | 2307 |  |  | `6ea81b34cde8924898ed8b7fffd4d54f3cf5daee45ec2fc21a762fa72f4493e7` |
| E17/V1.0/201208715_L1A_05.CSV | 2482528 | 7072 | 2012-03-27T15:00:00.000Z to 2012-03-27T15:59:38.000Z | `981362e1bab86568564471e34d7ec31b40b53069905a7febff5daef95b612897` |
| E17/V1.0/201208715_L1A_05.LBL | 2307 |  |  | `fb61ba39c4c7c175c3d8d634aaf6cd7630c501147f642186ba6db73b844f5a8b` |
| E17/V1.0/201208716_L1A_05.CSV | 19539310 | 55964 | 2012-03-27T16:00:10.000Z to 2012-03-27T17:00:02.000Z | `13ed6f8750f9b5883c81ad1b6bb1234075e6c8165d2ff46cfb60d4db7f553d79` |
| E17/V1.0/201208716_L1A_05.LBL | 2309 |  |  | `af8769036d204f752d2641d0133dceb58dfdc1adc894eac0515b284707d745d5` |
| E17/V1.0/201208717_L1A_05.CSV | 38122151 | 105740 | 2012-03-27T17:00:02.000Z to 2012-03-27T18:00:00.000Z | `e207c13efe7de739e8cc6ef527a466290e2316e54072f2aa808d0762d408cc32` |
| E17/V1.0/201208717_L1A_05.LBL | 2311 |  |  | `64adbbee9e087fa833b239c4bc670e84e665c741ba42b7770af6390de22bf513` |
| E17/V1.0/201208718_L1A_05.CSV | 51476577 | 105672 | 2012-03-27T18:00:00.000Z to 2012-03-27T19:00:01.000Z | `5f18810a5ffea6d2b78bf5b8dcbe4e29e498ed674a0ece0b1b6247ce7cbaa55b` |
| E17/V1.0/201208718_L1A_05.LBL | 2326 |  |  | `ee66184dfb16c94b9fea244574f3f143a4a2daf4b95b4093abcd2e249c90e10f` |
| E17/V1.0/201208719_L1A_05.CSV | 44374547 | 105808 | 2012-03-27T19:00:01.000Z to 2012-03-27T20:00:01.000Z | `1f4b5c1ad6ed5555b82a158ed5d8ca49b0ec41f75a8143583dfa379d39e23d11` |
| E17/V1.0/201208719_L1A_05.LBL | 2311 |  |  | `445b1d87385a366081908c968862966758b27ebeb6425a4000274d4749f0ceec` |
| E17/V1.0/201208720_L1A_05.CSV | 19881407 | 56848 | 2012-03-27T20:00:01.000Z to 2012-03-27T20:59:51.000Z | `17c5738af05dd6e309e7653148819b0d21022d92ade4fd64b31533c03fcd4ef2` |
| E17/V1.0/201208720_L1A_05.LBL | 2309 |  |  | `fd4b8e9ee37e1b66bf364e0900efde49668349118042125b16c91dd080f1a2c8` |
| E17/V1.0/201208721_L1A_05.CSV | 2472512 | 7072 | 2012-03-27T21:00:23.000Z to 2012-03-27T22:00:01.000Z | `6cda0225ec520afaac3bc5c741b24e4c8be7279ab0ed7a5ba7311f04c6c3f31d` |
| E17/V1.0/201208721_L1A_05.LBL | 2307 |  |  | `7d87db1f99f94271912e49cb7c87ff02b1eb62698e9c46de6a607899fe2bde67` |
| E17/V1.0/201208722_L1A_05.CSV | 2435192 | 7004 | 2012-03-27T22:00:33.000Z to 2012-03-27T22:59:36.000Z | `87f7c52397089e7a0592aefc0f3d69336d7201456014d6bc61349b42ab8443b2` |
| E17/V1.0/201208722_L1A_05.LBL | 2307 |  |  | `4cafee2f5d858546c5746ad299acbeca8ff6540429f75a7971a798c5c4bae94a` |
| E17/V1.0/201208723_L1A_05.CSV | 2459139 | 7072 | 2012-03-27T23:00:08.000Z to 2012-03-27T23:59:46.000Z | `ef75969745daee5c02ceed33b3dbaa876d7a0a90df432553dbfb4afd19334f0a` |
| E17/V1.0/201208723_L1A_05.LBL | 2307 |  |  | `e9c27debc9dcac870ba7f39b0f9473e7989cbaf1d1e9ba25e1c4afa9260ed9b9` |
| E17/V1.0/L1A_STRUCT_05.FMT | 28992 |  | format file | `8f16dd656dd0dd5748dac92d5589b6bda8b34b705587404e653052d3aeb01ebd` |

### E18 / V2.0  (base `https://pds-ppi.igpp.ucla.edu/data/CO-S-INMS-3-L1A-U-V2.0/DATA/2012/092_121_APR/105/`)

| file | bytes | rows | time range (UTC, label) | sha256 |
|---|---:|---:|---|---|
| E18/V2.0/201210500_L1A_06.CSV | 2526777 | 7072 | 2012-105T00:00:11 to 2012-105T00:59:49 | `c29274709f106f922154668d58d40f425b2a9f108dd7413d37eb53b45c56e4e2` |
| E18/V2.0/201210500_L1A_06.LBL | 2269 |  |  | `fe4740ed2d94686c69a9957747619eb10bbf37d266934a92ea63bb685fcf972e` |
| E18/V2.0/201210501_L1A_06.CSV | 2514433 | 7072 | 2012-105T01:00:21 to 2012-105T01:59:59 | `02e4d5f0cd853826a88933cb76c8c835e247f7ac2f74fc1a742c47a6447ce44e` |
| E18/V2.0/201210501_L1A_06.LBL | 2269 |  |  | `ca6cc2ca0a533ea51bc34f83a59b815e0561e3763e928ea48a71ed37b8d70c00` |
| E18/V2.0/201210502_L1A_06.CSV | 2568475 | 7004 | 2012-105T02:00:31 to 2012-105T02:59:41 | `c75b478a46ec6d215ab7dbeb3db041f3af5c47ea8c795574acbbeb7196f19a3b` |
| E18/V2.0/201210502_L1A_06.LBL | 2269 |  |  | `1188ade625c53484fe70464202c9cad1ac9a89c06bca8a70dfffd604260a427a` |
| E18/V2.0/201210503_L1A_06.CSV | 2609356 | 7072 | 2012-105T03:00:13 to 2012-105T03:59:51 | `92549cc598bcfe998a371fc957ae7724365b75a363327510470c3562263448b5` |
| E18/V2.0/201210503_L1A_06.LBL | 2269 |  |  | `7b8a1b6d4f08690f2486bf1382811e9a00c60e9b791ed6dbfb0a0ac341dfcd2e` |
| E18/V2.0/201210504_L1A_06.CSV | 2612144 | 7072 | 2012-105T04:00:23 to 2012-105T05:00:01 | `fcc3f62c4cc4ecb768c5923e882af7e8602a9355f3ca059a65fc1ac6081e3ec2` |
| E18/V2.0/201210504_L1A_06.LBL | 2269 |  |  | `f8d25f483358441264fecb72e41b892c0d31ac880f2d6c5b290ed1aecdbe214e` |
| E18/V2.0/201210505_L1A_06.CSV | 2607329 | 7004 | 2012-105T05:00:33 to 2012-105T05:59:36 | `bf15eeda52d88f3d8822b4fce471f467bd9b874fac4ff7e09f19c078b636d280` |
| E18/V2.0/201210505_L1A_06.LBL | 2269 |  |  | `82a8f98ad85d67bb3b19618a1e531ea0a314422a730a1ffe1934213b4b092aba` |
| E18/V2.0/201210506_L1A_06.CSV | 2640661 | 7072 | 2012-105T06:00:09 to 2012-105T06:59:46 | `593f1107fdfc2db32378f1b3752192d8b755cf6d7c64c720b3df7aad13d33be5` |
| E18/V2.0/201210506_L1A_06.LBL | 2269 |  |  | `c8b60576680681037ffed7cdab0cc58f5f9b8625497679122c1b3addffc22760` |
| E18/V2.0/201210507_L1A_06.CSV | 2632018 | 7072 | 2012-105T07:00:19 to 2012-105T07:59:56 | `5f5af5233b1ba44bb9c060b14fa7c0e6407e4d930756d8607bba65393fc5f288` |
| E18/V2.0/201210507_L1A_06.LBL | 2269 |  |  | `410477b2820052951e642c2146488ceb9f26a3d7003828d7c4057e6014aad4ae` |
| E18/V2.0/201210508_L1A_06.CSV | 2615906 | 7004 | 2012-105T08:00:29 to 2012-105T08:59:31 | `430d0a8da4ad290540252653bed228d41a7dec769abdc1e15987a049b5189ecd` |
| E18/V2.0/201210508_L1A_06.LBL | 2269 |  |  | `141637c26de7c581f2e280064fa1ff36df8965b1f0465fb5239cad1d67ce2908` |
| E18/V2.0/201210509_L1A_06.CSV | 2644790 | 7072 | 2012-105T09:00:04 to 2012-105T09:59:41 | `621a559bde69aeb6b070e4999cf2b1d8ce3b74829bebec268517f38a04915c24` |
| E18/V2.0/201210509_L1A_06.LBL | 2269 |  |  | `bdc0bb7d23687299c3d54b0e4a6ad4d702cb6e968f44442de4dfbf5a83fbf083` |
| E18/V2.0/201210510_L1A_06.CSV | 2628757 | 7072 | 2012-105T10:00:14 to 2012-105T10:59:51 | `a90b1299a9db9c4133cfb4fafbf7eb3a7bf5008e3a4a80746cc06c128d47147b` |
| E18/V2.0/201210510_L1A_06.LBL | 2269 |  |  | `ae3fd8a9994dbc5724f89b59c9e3b248750205f22b1678af1477750d5573e0c3` |
| E18/V2.0/201210511_L1A_06.CSV | 2622807 | 7072 | 2012-105T11:00:24 to 2012-105T12:00:01 | `6124168393598694bbd94c758a26ad992f48dacbeea0902553d602ba6c01c6fd` |
| E18/V2.0/201210511_L1A_06.LBL | 2269 |  |  | `30a57bf87b238aba72e3d09cd5a3a8a781252446c71249b6dbdf765793058205` |
| E18/V2.0/201210512_L1A_06.CSV | 37821517 | 102816 | 2012-105T12:00:34 to 2012-105T13:00:00 | `47adf116cfab58c8ef90f6a1516b0398ce6df947d237a4cb536b1dd897349423` |
| E18/V2.0/201210512_L1A_06.LBL | 2283 |  |  | `df118f8e5b5076ee7bfa1796b382cf2a91cb0596db67338fafde32ed5586d896` |
| E18/V2.0/201210513_L1A_06.CSV | 54348179 | 105740 | 2012-105T13:00:00 to 2012-105T14:00:01 | `a70340bdbaffb0dca3c3ef6aa997773c7e42bb3ff6bc6a66e7351dd42a03eee7` |
| E18/V2.0/201210513_L1A_06.LBL | 2297 |  |  | `11f36bce6e83e67f7b0b63e108befa45900b6a09f70916f05a8cb4d9594248c5` |
| E18/V2.0/201210514_L1A_06.CSV | 55087338 | 105740 | 2012-105T14:00:01 to 2012-105T15:00:01 | `faa5d16eb7dcf2fc37f8f54310c2e65041d3de618c70f6508af698bc1cf76e16` |
| E18/V2.0/201210514_L1A_06.LBL | 2276 |  |  | `9cd2329bc9a0dac6ed12947bff853add7855a4f99b3043d201441c056cf8e424` |
| E18/V2.0/201210515_L1A_06.CSV | 40095488 | 105740 | 2012-105T15:00:01 to 2012-105T16:00:00 | `17c93fe78d8c3de483b32cf295c9454fe3829b56131bad4dbdf98ed534983f5b` |
| E18/V2.0/201210515_L1A_06.LBL | 2276 |  |  | `ec22528d2a315b41f86d717eca3f082b7ee7e5a1e6868f0056c4a039d7f9e467` |
| E18/V2.0/201210516_L1A_06.CSV | 3807640 | 9996 | 2012-105T16:00:00 to 2012-105T16:59:42 | `94f9ed3876183eacad1723744575c4c6bf03c60324ca26b0ce6c029d8612f296` |
| E18/V2.0/201210516_L1A_06.LBL | 2269 |  |  | `977ea5bef2763878a46091a564a18ed75ed34daaa75dea2ca651d4fd9e83740b` |
| E18/V2.0/201210517_L1A_06.CSV | 2705798 | 7072 | 2012-105T17:00:14 to 2012-105T17:59:52 | `436c48d83210f4cbedc4be7a2e80b09a0dd525247061c298fc3b609547127467` |
| E18/V2.0/201210517_L1A_06.LBL | 2269 |  |  | `9a218bccf7cc6e6bd87cee985fbf4fdd8c6fe97fe791457270958baa8fde121c` |
| E18/V2.0/201210518_L1A_06.CSV | 2673959 | 7004 | 2012-105T18:00:24 to 2012-105T18:59:27 | `130afcfc96f75d946a0c53c74aac70e0a7e51f38794a1ab2c92f525c0cadb9e6` |
| E18/V2.0/201210518_L1A_06.LBL | 2269 |  |  | `3071fe1bafa31c45d775dc3b0430c941cbbdb5dd1e211807288200a1236d428c` |
| E18/V2.0/201210519_L1A_06.CSV | 2672333 | 7072 | 2012-105T19:00:00 to 2012-105T19:59:37 | `05030fe40b7ce876f2b0b31bde8d4e63b6861d4fab8b653110d98f8e9ee79a0e` |
| E18/V2.0/201210519_L1A_06.LBL | 2269 |  |  | `1216be6e930f51d78cbad685d4955352354589d5502740dd13bd75c5c8a4dda5` |
| E18/V2.0/201210520_L1A_06.CSV | 2761465 | 7072 | 2012-105T20:00:10 to 2012-105T20:59:47 | `24b42d3b75caeeb6e57b80da03ebddc32070ac29df1208d72ea22b960c70bf87` |
| E18/V2.0/201210520_L1A_06.LBL | 2279 |  |  | `8bbe1f689daaaa745fd40082a3e8b51e83b8198b22680156f6cf8f12620153d5` |
| E18/V2.0/201210521_L1A_06.CSV | 2687033 | 7072 | 2012-105T21:00:20 to 2012-105T21:59:57 | `c52c7ca30688b05ddeed420708f86906f9f05ae5df6c2994a7ac257c102029d8` |
| E18/V2.0/201210521_L1A_06.LBL | 2279 |  |  | `da6e6122baa63e3109f54472ec01259543e712b6103bd576aa2dc2e0af0f7194` |
| E18/V2.0/201210522_L1A_06.CSV | 2603930 | 7004 | 2012-105T22:00:30 to 2012-105T22:59:32 | `3936b2bc51d34aab787272ef35e8b87ed63f9fb36ef678d438e629065b80cfeb` |
| E18/V2.0/201210522_L1A_06.LBL | 2269 |  |  | `09c9ed474937cd615f9162cf40124c19d45f16fc395e565883bac59e49aa3815` |
| E18/V2.0/201210523_L1A_06.CSV | 2623987 | 7072 | 2012-105T23:00:05 to 2012-105T23:59:42 | `a32dc39e175117ecec79ec9a5c3fd70afa066ffef0f62e3477b38ec5d9c84597` |
| E18/V2.0/201210523_L1A_06.LBL | 2269 |  |  | `3fb0f38cf7501fd104e2359faf0386b61f141514370b83d7e4b650f7a8bd43f5` |
| E18/V2.0/L1A_STRUCT_06.FMT | 34115 |  | format file | `d1ba06adb6ee099cd9e8a46dce4eed64160f8f64ca50eb68a902d15f25b4ad29` |

### E18 / V1.0  (base `https://pds-ppi.igpp.ucla.edu/data/CO-S-INMS-3-L1A-U-V1.0/DATA/SATURN/2012/092_121_APR/105/`)

| file | bytes | rows | time range (UTC, label) | sha256 |
|---|---:|---:|---|---|
| E18/V1.0/201210500_L1A_05.CSV | 2399219 | 7072 | 2012-04-14T00:00:11.000Z to 2012-04-14T00:59:49.000Z | `9187c944c5e432ea7b09e7323c9023dae2a88b724e816bb6a43d028660d93bbc` |
| E18/V1.0/201210500_L1A_05.LBL | 2319 |  |  | `b04a976b2bc8524ce8480f51eb68c4c53a25f6044d2bbeb3e315f3b38bb8d366` |
| E18/V1.0/201210501_L1A_05.CSV | 2386890 | 7072 | 2012-04-14T01:00:21.000Z to 2012-04-14T01:59:59.000Z | `ec11474c1730370cce8b83b8057a4e73b2f1e48e90ed23e75bbc5150018a85e7` |
| E18/V1.0/201210501_L1A_05.LBL | 2319 |  |  | `a495e58f4f284051f1e7e578f094a0fd0bab98a2efbd23545a98c2771b7a6bfa` |
| E18/V1.0/201210502_L1A_05.CSV | 2436475 | 7004 | 2012-04-14T02:00:31.000Z to 2012-04-14T02:59:41.000Z | `420b19053b75673752b7e5c225d6cf9cfbeaae81881fc1ad704b9378b87c7a53` |
| E18/V1.0/201210502_L1A_05.LBL | 2319 |  |  | `58d2486d79a9d2f8cc9713ddf359c44dec7e58501eeb9ebe5e431dabca9cddf2` |
| E18/V1.0/201210503_L1A_05.CSV | 2474816 | 7072 | 2012-04-14T03:00:13.000Z to 2012-04-14T03:59:51.000Z | `e11adb603da23954b3c578faaa9c2ef0ed9dab0075e7d06670e49c38011ce398` |
| E18/V1.0/201210503_L1A_05.LBL | 2319 |  |  | `0515657c6b5f3908f575f733232af463dc13de97a80bd3ecfc34ee61bea8cd74` |
| E18/V1.0/201210504_L1A_05.CSV | 2477260 | 7072 | 2012-04-14T04:00:23.000Z to 2012-04-14T05:00:01.000Z | `706a62bb17447021aea0210d560f86a21ef653c1586a6a68c0a6b229067609df` |
| E18/V1.0/201210504_L1A_05.LBL | 2319 |  |  | `6f59645eeca0b1d4d4e14e5ab22616c2acc4d81a6fb0fb2d6e1fbf8645da7d2c` |
| E18/V1.0/201210505_L1A_05.CSV | 2471481 | 7004 | 2012-04-14T05:00:33.000Z to 2012-04-14T05:59:36.000Z | `5211938ef8a78e9ffe05aabda0f788bdf3dfe69324c33c1b4b106a636c9d88c2` |
| E18/V1.0/201210505_L1A_05.LBL | 2319 |  |  | `34cda75b08b674a86ce0b223a7ec398b47116b543255e9acb616c66648453c1e` |
| E18/V1.0/201210506_L1A_05.CSV | 2501301 | 7072 | 2012-04-14T06:00:09.000Z to 2012-04-14T06:59:46.000Z | `852c362ef66523e8ed48da5f2369a0fa85bb41cc644267e99275f5594892aa9b` |
| E18/V1.0/201210506_L1A_05.LBL | 2319 |  |  | `b881678766be3d38b3b26bb3bbe5d18033f8ac36f337f396f535cfb5cef49a45` |
| E18/V1.0/201210507_L1A_05.CSV | 2489478 | 7072 | 2012-04-14T07:00:19.000Z to 2012-04-14T07:59:56.000Z | `ea70fe9559e7c51ef2a3a8ad3c98e17bc93ee1be9d5ea62b4f71822363b1a316` |
| E18/V1.0/201210507_L1A_05.LBL | 2319 |  |  | `7e39888a619685bcad30bfe7512a359e63e4d12f8bc18a474a5008ca3442b707` |
| E18/V1.0/201210508_L1A_05.CSV | 2471441 | 7004 | 2012-04-14T08:00:29.000Z to 2012-04-14T08:59:31.000Z | `24707d2854c1e1bb076ee6a7f3f2e66e84eb7696a34b8817b33cde2c9ed8f4d4` |
| E18/V1.0/201210508_L1A_05.LBL | 2319 |  |  | `ec063adadb8786d61979c650dac7de504297bf726c16964d1a51518f449d69b1` |
| E18/V1.0/201210509_L1A_05.CSV | 2493447 | 7072 | 2012-04-14T09:00:04.000Z to 2012-04-14T09:59:41.000Z | `fcae56a17710eef124dd78f33439b7f9c91be01aaff70cf5b205908ba8c43f31` |
| E18/V1.0/201210509_L1A_05.LBL | 2319 |  |  | `29a377874044be4d667b3efc62516a20d643167d85b83c48d3bc4962ba6a10e9` |
| E18/V1.0/201210510_L1A_05.CSV | 2470862 | 7072 | 2012-04-14T10:00:14.000Z to 2012-04-14T10:59:51.000Z | `9c050a387680a392f71116083c2f4a5fdaaeacf03dc704b971cfa438f2e9d803` |
| E18/V1.0/201210510_L1A_05.LBL | 2319 |  |  | `c1428f5d77b941fcd62217b33a625230dbf05f940a0476dbe5adf296a324f4e0` |
| E18/V1.0/201210511_L1A_05.CSV | 2457242 | 7072 | 2012-04-14T11:00:24.000Z to 2012-04-14T12:00:01.000Z | `7627ed04795ef8b1123a36f3e3b251c0aaa2b70ad39dc5548f5c6b140f4b2763` |
| E18/V1.0/201210511_L1A_05.LBL | 2319 |  |  | `3171a04b8d5994b2815ee5ba650be5c0eee8220e5597d8ed7dca7e01dac1190b` |
| E18/V1.0/201210512_L1A_05.CSV | 36021783 | 102816 | 2012-04-14T12:00:34.000Z to 2012-04-14T13:00:00.000Z | `218f4f72d604b4c676f7287cd9fbbe086c2068fc056030f186ce70798482cc0e` |
| E18/V1.0/201210512_L1A_05.LBL | 2323 |  |  | `73fea9e6cc5c70091ee6e7e2f2133695d92512e2c4655313a24698f5f007d680` |
| E18/V1.0/201210513_L1A_05.CSV | 51278323 | 105740 | 2012-04-14T13:00:00.000Z to 2012-04-14T14:00:01.000Z | `f0d3f8dbe458ebda14ef5705bc257dbaf6d5ecdd68e4c81700f011cf05402655` |
| E18/V1.0/201210513_L1A_05.LBL | 2338 |  |  | `3e7d4d3cd32d2990b8c5771aebbc0d99d7c8a91bcd7a484a949b16c5d1d2083a` |
| E18/V1.0/201210514_L1A_05.CSV | 51758971 | 105672 | 2012-04-14T14:00:01.000Z to 2012-04-14T15:00:01.000Z | `1e34e6e2301d112eb6486d99c54e9fefb23c1fc8e639bb897173e35dd194b7a0` |
| E18/V1.0/201210514_L1A_05.LBL | 2338 |  |  | `3478aea29da4151aa10639f7489ccd085c7908fcfd0b0d95b49db212a6c88fd0` |
| E18/V1.0/201210515_L1A_05.CSV | 37367322 | 105672 | 2012-04-14T15:00:01.000Z to 2012-04-14T16:00:00.000Z | `88fd54b1ed305488bcd26bfd9a18fb6302b676ac6c3a1133eec7bccee5edaffe` |
| E18/V1.0/201210515_L1A_05.LBL | 2323 |  |  | `621bae017769ac9a6d9cde6d6f9f55fe41ed42ebd1bc63d07bf6279717f9cc47` |
| E18/V1.0/201210516_L1A_05.CSV | 3514715 | 9996 | 2012-04-14T16:00:00.000Z to 2012-04-14T16:59:42.000Z | `3f5a1ac0a4a3ea72a8136d1ec48c046d01f2773ab073532848e3e2a60c0710df` |
| E18/V1.0/201210516_L1A_05.LBL | 2319 |  |  | `ae1ed6ccdfb7766dc3d044bbd5d0aca909678798a8f0f17aded0c2035f29ce4b` |
| E18/V1.0/201210517_L1A_05.CSV | 2491345 | 7072 | 2012-04-14T17:00:14.000Z to 2012-04-14T17:59:52.000Z | `2b21730351b801cd522211ebbba9615e57b40042a0ba49de5b726d1a95cd48ee` |
| E18/V1.0/201210517_L1A_05.LBL | 2319 |  |  | `906a4dfa1d5f451bf32b7ac3e228241d8aafa9d9630b9cadcbc865a3f05788a0` |
| E18/V1.0/201210518_L1A_05.CSV | 2463591 | 7004 | 2012-04-14T18:00:24.000Z to 2012-04-14T18:59:27.000Z | `f45642f9aba80b065df5e6c4041abb7ef1d33356e4085e3b0e9f8299f6bb8e63` |
| E18/V1.0/201210518_L1A_05.LBL | 2319 |  |  | `a5cf2accc497458d749c42fda6a05e157c93b6cc0603c058c6d0745347b2de55` |
| E18/V1.0/201210519_L1A_05.CSV | 2473179 | 7072 | 2012-04-14T19:00:00.000Z to 2012-04-14T19:59:37.000Z | `c18e779947ff238575bb2969aef90ca96a005a3a3dd9273b70ddbe2e13ad7b78` |
| E18/V1.0/201210519_L1A_05.LBL | 2319 |  |  | `477e401024853ac507cf985c6de54075ff67a662903e97d646a91436a3cc28e0` |
| E18/V1.0/201210520_L1A_05.CSV | 2582086 | 7072 | 2012-04-14T20:00:10.000Z to 2012-04-14T20:59:47.000Z | `e5d9f699c1f4796d177f61f5d8b4ed134b80a603a8535034f3ed5c292049f2bd` |
| E18/V1.0/201210520_L1A_05.LBL | 2319 |  |  | `985b522eced5e934bbafe4b61684b535c3a64bf2e04f8225f8db00fa4a65f644` |
| E18/V1.0/201210521_L1A_05.CSV | 2523377 | 7072 | 2012-04-14T21:00:20.000Z to 2012-04-14T21:59:57.000Z | `4ac0c8a861f61ed63357e534b479313997a3308bf6f0f82da18cf57cbeec7731` |
| E18/V1.0/201210521_L1A_05.LBL | 2319 |  |  | `d4c410030fdd9b7097b4ee9fde0ef08b244b4a053a5e17dea3ede26992185dec` |
| E18/V1.0/201210522_L1A_05.CSV | 2449785 | 7004 | 2012-04-14T22:00:30.000Z to 2012-04-14T22:59:32.000Z | `07a5ffe8b0bb28632b7c52618265dbfd16ccaf27acd3f0d98bf41611062016f2` |
| E18/V1.0/201210522_L1A_05.LBL | 2319 |  |  | `56b775b991a7dc59135a02097998df1c24253464b3293f776d4a5f9afa8fdee0` |
| E18/V1.0/201210523_L1A_05.CSV | 2467050 | 7072 | 2012-04-14T23:00:05.000Z to 2012-04-14T23:59:42.000Z | `ba3294ba0e079842fafadf3ea1bb0a676672e7e82090e68b7a8f427bf26fe7a2` |
| E18/V1.0/201210523_L1A_05.LBL | 2319 |  |  | `4dc628f8e1358e46db843ae4a9974460eeda8c79855c0e7cd1f2773f3d077cf4` |
| E18/V1.0/L1A_STRUCT_05.FMT | 28992 |  | format file | `8f16dd656dd0dd5748dac92d5589b6bda8b34b705587404e653052d3aeb01ebd` |

### E21 / V2.0  (base `https://pds-ppi.igpp.ucla.edu/data/CO-S-INMS-3-L1A-U-V2.0/DATA/2015/274_304_OCT/301/`)

| file | bytes | rows | time range (UTC, label) | sha256 |
|---|---:|---:|---|---|
| E21/V2.0/201530100_L1A_06.CSV | 2522425 | 7072 | 2015-301T00:00:01 to 2015-301T00:59:38 | `57067395cf296943cad99a70b9ddec556463824337420bf0a4308b98c045a39f` |
| E21/V2.0/201530100_L1A_06.LBL | 2268 |  |  | `626a4955878c39c856e07031e33c7b287f7550d52f5bc89fbaeeb2a0594f8381` |
| E21/V2.0/201530101_L1A_06.CSV | 2517894 | 7072 | 2015-301T01:00:11 to 2015-301T01:59:48 | `b1b21bafdfcfa86240989732d1b58c754e3371b91b8aa89b2e9740213b2e26c0` |
| E21/V2.0/201530101_L1A_06.LBL | 2268 |  |  | `1927bb7409adf9b2a951d445b692f14c18ad49d42fd1b5924c0c1f98b5f9b632` |
| E21/V2.0/201530102_L1A_06.CSV | 2531309 | 7072 | 2015-301T02:00:21 to 2015-301T02:59:58 | `19900d3aef3f197f1cd1bfc71f23d195b8cec8f1913f508ea04a77533839ef19` |
| E21/V2.0/201530102_L1A_06.LBL | 2268 |  |  | `e6d84e23d42c6b2dd71ca4c7b89d949efd1493411eed262058047c72047d23de` |
| E21/V2.0/201530103_L1A_06.CSV | 2624777 | 7004 | 2015-301T03:00:31 to 2015-301T03:59:57 | `2e33355e3ba526cf4a316a169392daeddc393192c32ad693d4eb8b75e3d18be8` |
| E21/V2.0/201530103_L1A_06.LBL | 2268 |  |  | `5ac6ec094b889917ba7a960402f47e2838f73f66d4a0aa7511668dc198f5b42b` |
| E21/V2.0/201530104_L1A_06.CSV | 2683437 | 7004 | 2015-301T04:00:29 to 2015-301T04:59:32 | `b464f91a1cbf5e945737c0daebca12ae69d86eb09f24d055488d171cdba30eca` |
| E21/V2.0/201530104_L1A_06.LBL | 2268 |  |  | `2f33c339b8fce11bc1fc11177581339e8c228999745f76d2d26e180096da797d` |
| E21/V2.0/201530105_L1A_06.CSV | 2704074 | 7072 | 2015-301T05:00:04 to 2015-301T05:59:42 | `73774cf0a035a329ab428b2ccbb74743b1ae32612244356668e0ae4465adf0a3` |
| E21/V2.0/201530105_L1A_06.LBL | 2268 |  |  | `546815ed6870d4735f053c5697acc561bb0987396fd19fef4d9de31c2a1c34d3` |
| E21/V2.0/201530106_L1A_06.CSV | 2713129 | 7072 | 2015-301T06:00:14 to 2015-301T06:59:52 | `2a5a11dd2d9dce77fbca62028ffacfabea4cb4892d31c3f46e94b40f1d839541` |
| E21/V2.0/201530106_L1A_06.LBL | 2268 |  |  | `58ea12a887aa94d2888dd9fa736daebbc435ef9d6520195bde89b9b8b5842c0b` |
| E21/V2.0/201530107_L1A_06.CSV | 2733075 | 7072 | 2015-301T07:00:24 to 2015-301T08:00:02 | `939cf8e19ffba6ff9cfec47a681d9fa1c5c63ab515155179b568026eca1a0cfa` |
| E21/V2.0/201530107_L1A_06.LBL | 2268 |  |  | `bed13b136e6fe50a4c0938278821d050a4f139515a14b98789ad7ec1def890bd` |
| E21/V2.0/201530108_L1A_06.CSV | 2688589 | 7004 | 2015-301T08:00:34 to 2015-301T08:59:37 | `1d7be052bae7b770e6970611e0e76d8c1f24d7b9377c9557e519bc4b6d0fd72d` |
| E21/V2.0/201530108_L1A_06.LBL | 2268 |  |  | `7f93ca19a540327c2932553180e5b2cf2e5a7afb8dd25c79ae652541735bfd20` |
| E21/V2.0/201530109_L1A_06.CSV | 2767733 | 7072 | 2015-301T09:00:09 to 2015-301T09:59:47 | `4721e627772ca9c3bab05df0096549fa2be2ae5b90713b8a6c6d01d1a7046ee7` |
| E21/V2.0/201530109_L1A_06.LBL | 2268 |  |  | `9b5808c9caf003359a26540c26608fdd6aaf6365c075c783f61bbf7905bba842` |
| E21/V2.0/201530110_L1A_06.CSV | 2699574 | 6936 | 2015-301T10:00:19 to 2015-301T10:59:57 | `7d02afa634dee8442b126480ef24f06c82852547e2d7110c6f4b2537ff5527f2` |
| E21/V2.0/201530110_L1A_06.LBL | 2268 |  |  | `7d129072e8dc0523c73d3492fe9775e9f5c2f099dbe2410934541445083e3d24` |
| E21/V2.0/201530111_L1A_06.CSV | 2755502 | 7004 | 2015-301T11:00:29 to 2015-301T11:59:32 | `4844fac37ef2bb853fd3f49c9b42a4fbf3a6d5d2467194fb14c0f6cb1c1fc5d6` |
| E21/V2.0/201530111_L1A_06.LBL | 2268 |  |  | `0eb6e44f754b3f88b09c96b243ce9043fb3e2359d8da0b0bf20887f9098177ed` |
| E21/V2.0/201530112_L1A_06.CSV | 2783494 | 7072 | 2015-301T12:00:05 to 2015-301T12:59:42 | `a3d156bcf35aef47bc3c0400e4003acaa9d6318106ffc2575a9231a69db1885b` |
| E21/V2.0/201530112_L1A_06.LBL | 2268 |  |  | `208c3087ace80dc630df6b4b003b34a684920c1b0c3d5e70c4a83312c0f3f2c9` |
| E21/V2.0/201530113_L1A_06.CSV | 26091509 | 68136 | 2015-301T13:00:15 to 2015-301T14:00:01 | `32288bd64843a25a648ee1f4a51677b52b48b962dd7511252079d7add15215bc` |
| E21/V2.0/201530113_L1A_06.LBL | 2270 |  |  | `ccf1c8192dff080b62f5418eda328a9051ec629e4974d99efaa4290d3b0376d7` |
| E21/V2.0/201530114_L1A_06.CSV | 50273670 | 105740 | 2015-301T14:00:02 to 2015-301T15:00:00 | `1c060fca09ba2e6bd09f7beab995f8628227bf09b471325790e6d59dd356ed3c` |
| E21/V2.0/201530114_L1A_06.LBL | 2275 |  |  | `11f9c4cc55e7c007a974d560875203e07dc5f22e2db7ae4b04ec11856843600d` |
| E21/V2.0/201530115_L1A_06.CSV | 55068953 | 105604 | 2015-301T15:00:00 to 2015-301T16:00:01 | `27f592d58e7ecf2af0701647eddd04ad856f4acb20f265c6194cb5372561647b` |
| E21/V2.0/201530115_L1A_06.LBL | 2275 |  |  | `9aaf98d0587eec58be62cf4ffb17375865752e0d5f6cf55e0fe6316a1b8caab3` |
| E21/V2.0/201530116_L1A_06.CSV | 44894100 | 105808 | 2015-301T16:00:01 to 2015-301T17:00:01 | `04e2f4efdd0bf2c7617c450c765beb56af8967616b93168d653f63839225352e` |
| E21/V2.0/201530116_L1A_06.LBL | 2275 |  |  | `b9b2e695ce9d3e11c963bc1ea4462afe2ac857bcbe505ba578b1d2682cda9ee3` |
| E21/V2.0/201530117_L1A_06.CSV | 20863671 | 56644 | 2015-301T17:00:01 to 2015-301T17:59:44 | `03643ab97608d3301cd32c0b540e6b2ad81e6fce655720f2e32cca5090e10aa0` |
| E21/V2.0/201530117_L1A_06.LBL | 2270 |  |  | `e4ee3688860938e17ada517f9616af9fec51d664dcd56abb1ebb11bd3a9eb2b8` |
| E21/V2.0/201530118_L1A_06.CSV | 2643371 | 7072 | 2015-301T18:00:16 to 2015-301T18:59:54 | `91f23218730a2429d713547919f56054e1306751eae287c23de594195a004f54` |
| E21/V2.0/201530118_L1A_06.LBL | 2268 |  |  | `4f2c240b584dd0b34b0f8710c1692c189d45634d10a44826d29bb0abe9ab6e2f` |
| E21/V2.0/201530119_L1A_06.CSV | 2614351 | 7004 | 2015-301T19:00:26 to 2015-301T19:59:29 | `007b59f52a2c627883d31b2cae864ec36ddbc2616927ece545303e12c361ba5c` |
| E21/V2.0/201530119_L1A_06.LBL | 2268 |  |  | `d721ebb71a605db659d8d8391e8ba7b0729831d8d1f836a1c65e7c45bbc2d35f` |
| E21/V2.0/201530120_L1A_06.CSV | 2651333 | 7072 | 2015-301T20:00:01 to 2015-301T20:59:39 | `1bde7d733469cade49f007e17fda0d056a9e741a2dfda658cc4888057efc14fa` |
| E21/V2.0/201530120_L1A_06.LBL | 2268 |  |  | `bdc9b1710ad47b4eb08a61aaf65688478faa138adb2ac9f27e3ade37ddf8c975` |
| E21/V2.0/201530121_L1A_06.CSV | 2652661 | 7072 | 2015-301T21:00:11 to 2015-301T21:59:49 | `d0d24720a7470458859f5b7fae2d142bae9d3fd95f082adad5b5179d2c065904` |
| E21/V2.0/201530121_L1A_06.LBL | 2268 |  |  | `8f055fa6f5648fa842a94382b91797731d52f88ed9ed1f353c1635c14a0acd0d` |
| E21/V2.0/201530122_L1A_06.CSV | 2657646 | 7072 | 2015-301T22:00:21 to 2015-301T22:59:59 | `87dd184bbe57fc5a29eb20c66bf5d53339b37df6c6d3bcd1cadc11e662dfdf46` |
| E21/V2.0/201530122_L1A_06.LBL | 2268 |  |  | `f5140c4873f37caa98a1c4546ac2b98c2000401208d28041feee3f269e0c5579` |
| E21/V2.0/201530123_L1A_06.CSV | 2629175 | 7004 | 2015-301T23:00:31 to 2015-301T23:59:34 | `96d55099ed00ba17a2830894e815897a27000e37ab7ec0d65448655b4d020bcc` |
| E21/V2.0/201530123_L1A_06.LBL | 2268 |  |  | `cfbdff49b41df8501210a357a01f4bcca64beffe260eaa7536a8341ee74722dd` |
| E21/V2.0/L1A_STRUCT_06.FMT | 34115 |  | format file | `d1ba06adb6ee099cd9e8a46dce4eed64160f8f64ca50eb68a902d15f25b4ad29` |

### E21 / V1.0  (base `https://pds-ppi.igpp.ucla.edu/data/CO-S-INMS-3-L1A-U-V1.0/DATA/SATURN/2015/274_304_OCT/301/`)

| file | bytes | rows | time range (UTC, label) | sha256 |
|---|---:|---:|---|---|
| E21/V1.0/201530100_L1A_06.CSV | 2522422 | 7072 | 2015-10-28T00:00:01.000Z to 2015-10-28T00:59:38.000Z | `6a3e4459f72c80e11fb56f7294c92dca4b46d2976b77fd13b4cfed29e0e180ef` |
| E21/V1.0/201530100_L1A_06.LBL | 2273 |  |  | `a52260d4b31c1bff7a6a63ce8bb318ff75aeeab614be1b99d8bece639c876ab1` |
| E21/V1.0/201530101_L1A_06.CSV | 2518099 | 7072 | 2015-10-28T01:00:11.000Z to 2015-10-28T01:59:48.000Z | `acf18c539a6f971250099b2d9a626788f056fe3a314b4af9f32310c1aa1e5899` |
| E21/V1.0/201530101_L1A_06.LBL | 2273 |  |  | `dbf3cf201e36a66c4e2df744479f272aa1ec5fce81f3c71d8f9c8db7ed5887b8` |
| E21/V1.0/201530102_L1A_06.CSV | 2531181 | 7072 | 2015-10-28T02:00:21.000Z to 2015-10-28T02:59:58.000Z | `dae1bebe329df413e3b0da588c4d8e7a8f52391e3ea2e6e0d89e2f489a2f1f4f` |
| E21/V1.0/201530102_L1A_06.LBL | 2273 |  |  | `d5c0e192833653ce4d18e10f59d9dbdbd3b5e84fe622b891bf58289dd69c8248` |
| E21/V1.0/201530103_L1A_06.CSV | 2624759 | 7004 | 2015-10-28T03:00:31.000Z to 2015-10-28T03:59:57.000Z | `50d89f9016d74eba6c047bbb51e7504b61150f3d19da1c3a632d4758d93775f8` |
| E21/V1.0/201530103_L1A_06.LBL | 2273 |  |  | `31f5a749902c1c5601d568428e8ab062f12cbf0af298362a4da8c1fbcac319bc` |
| E21/V1.0/201530104_L1A_06.CSV | 2683430 | 7004 | 2015-10-28T04:00:29.000Z to 2015-10-28T04:59:32.000Z | `563984466840cefcd544fac757dc1b0a19b9e188e2191deefa22f8f5f526705b` |
| E21/V1.0/201530104_L1A_06.LBL | 2273 |  |  | `15f28236d851a612d9e4159cb297faa898eed01d50d4add819f3200a596d51d5` |
| E21/V1.0/201530105_L1A_06.CSV | 2704019 | 7072 | 2015-10-28T05:00:04.000Z to 2015-10-28T05:59:42.000Z | `9bc88b0b22367ce01d2f3e88741ca609d54e233e7f33abc719f013f87bc0c977` |
| E21/V1.0/201530105_L1A_06.LBL | 2273 |  |  | `ba22736c64c0b67fa025047dd012c1c675ce93c0a7aaf03a2f43a199d5debb3c` |
| E21/V1.0/201530106_L1A_06.CSV | 2713139 | 7072 | 2015-10-28T06:00:14.000Z to 2015-10-28T06:59:52.000Z | `78b64c05999157d9e9743e6ad05f1b9058e2ee19e2172f7a5f607a9f02c69862` |
| E21/V1.0/201530106_L1A_06.LBL | 2273 |  |  | `475c53cf285b9ed635ab4dee0e5a4057bb1c5ed444a978d75a5d3349276ca913` |
| E21/V1.0/201530107_L1A_06.CSV | 2733149 | 7072 | 2015-10-28T07:00:24.000Z to 2015-10-28T08:00:02.000Z | `b5843b2be4593e750189802b131823e42505917e935463798aea7e5d44f1c8ff` |
| E21/V1.0/201530107_L1A_06.LBL | 2273 |  |  | `40bec33fb3bb2f1e6d4ad22dee9d9f8eecf4b2117c9d2c2bd1e16369a843f556` |
| E21/V1.0/201530108_L1A_06.CSV | 2688587 | 7004 | 2015-10-28T08:00:34.000Z to 2015-10-28T08:59:37.000Z | `5fba957e6753019efcf65f9c5d3c8ad8f188e47975f97a1dea8c12eda35d5f9d` |
| E21/V1.0/201530108_L1A_06.LBL | 2273 |  |  | `de2bcc8056cc6fe6d92126bd136409d131e596485c1f48fae90f66545bc2e99d` |
| E21/V1.0/201530109_L1A_06.CSV | 2767664 | 7072 | 2015-10-28T09:00:09.000Z to 2015-10-28T09:59:47.000Z | `6c36545cd8a4f9fbbd06bd4ffbcd797fbb0cb7da77c41d8d392f8d7db2feb035` |
| E21/V1.0/201530109_L1A_06.LBL | 2273 |  |  | `f61a4a27ce9a0249a8972a4ff0dbeeb3642add5971cd9c5b981f14717b258b2e` |
| E21/V1.0/201530110_L1A_06.CSV | 2699570 | 6936 | 2015-10-28T10:00:19.000Z to 2015-10-28T10:59:57.000Z | `569c23b22b66aebf148697d82a680d988d3b819ea70ebf1354e7bf1118bf8c69` |
| E21/V1.0/201530110_L1A_06.LBL | 2273 |  |  | `978ef8f5f6147f7e0c5a11891b0c3f7b185886edafad6ed639470671821ef32b` |
| E21/V1.0/201530111_L1A_06.CSV | 2755546 | 7004 | 2015-10-28T11:00:29.000Z to 2015-10-28T11:59:32.000Z | `6fce42ab86e5fda48413a9490343e63f4b4f3053f5f091b7be47cd81aac54660` |
| E21/V1.0/201530111_L1A_06.LBL | 2273 |  |  | `c0ef08bc8cdeb3e0a9b61d2f1b79e0c0418e1b6e799c74de2bbcb3aac674dbf3` |
| E21/V1.0/201530112_L1A_06.CSV | 2783483 | 7072 | 2015-10-28T12:00:05.000Z to 2015-10-28T12:59:42.000Z | `c0d8b429d5473c8c9321f9ce1de55270cf99925d849993cd5eb18ee64a0d22d1` |
| E21/V1.0/201530112_L1A_06.LBL | 2273 |  |  | `64a50a998604512fd94e892982722ebcadb78a313c0dea5c39ac58b4f6fb57af` |
| E21/V1.0/201530113_L1A_06.CSV | 26091502 | 68136 | 2015-10-28T13:00:15.000Z to 2015-10-28T14:00:01.000Z | `0046c5500d9a5f035a655e9bb69bc617e083920858ad7242bf840fb0044f5259` |
| E21/V1.0/201530113_L1A_06.LBL | 2275 |  |  | `81ebfe415ef2caad2bffd6d6238b28033eb6da99a75f0b3365f7865d40d8fd18` |
| E21/V1.0/201530114_L1A_06.CSV | 50226672 | 105740 | 2015-10-28T14:00:02.000Z to 2015-10-28T15:00:00.000Z | `38f274cf881020ad9ff3ff80174c8729840ac49631b9c95d1256e9df14bbd2ca` |
| E21/V1.0/201530114_L1A_06.LBL | 2277 |  |  | `2916a022f24e30efe96436f6f1ee07a26e44e0f6fbd62c8d38b68414417bd7cc` |
| E21/V1.0/201530115_L1A_06.CSV | 55098274 | 105604 | 2015-10-28T15:00:00.000Z to 2015-10-28T16:00:01.000Z | `b1bf70a8a8206921c28cc808d589e481c025aeeed0a88b0cbad544ca3034161a` |
| E21/V1.0/201530115_L1A_06.LBL | 2292 |  |  | `d08d8b67466bf1b42429b7a80deb0ad852a8040c08b722b2bc154d78b758a274` |
| E21/V1.0/201530116_L1A_06.CSV | 44933892 | 105808 | 2015-10-28T16:00:01.000Z to 2015-10-28T17:00:01.000Z | `2faf84118221ae42a8f6f6de4c0d22e86372d4a5afb3763828094a824f7e8a0c` |
| E21/V1.0/201530116_L1A_06.LBL | 2277 |  |  | `7d6edf56c4c9ef35499c66b15e253c1fe49388738be1dc243f8080f91d4a5ac1` |
| E21/V1.0/201530117_L1A_06.CSV | 20863652 | 56644 | 2015-10-28T17:00:01.000Z to 2015-10-28T17:59:44.000Z | `35c4b935c9565fd5e36e3074c41fa870eec3f79a6f8843d382c15cee21994fd2` |
| E21/V1.0/201530117_L1A_06.LBL | 2275 |  |  | `60f2303f1720f758596aae41fbd86843ae013693739d49dc70661ddbc3715c50` |
| E21/V1.0/201530118_L1A_06.CSV | 2643305 | 7072 | 2015-10-28T18:00:16.000Z to 2015-10-28T18:59:54.000Z | `5e217e41322151961bd1e117f3f4101af312822890f943c9a376e10ac43a02a5` |
| E21/V1.0/201530118_L1A_06.LBL | 2273 |  |  | `ed1d1a6e682c93d7667cee9540959d610a7c478408917334ed5401b219d11b36` |
| E21/V1.0/201530119_L1A_06.CSV | 2614352 | 7004 | 2015-10-28T19:00:26.000Z to 2015-10-28T19:59:29.000Z | `20367274f459e9eab490d6e5516af59162a14925a7ff5d715e9501220cf32298` |
| E21/V1.0/201530119_L1A_06.LBL | 2273 |  |  | `46dd5f3671a1eb948abb0095962d188fb865796a299b37ecd4bab932754aef04` |
| E21/V1.0/201530120_L1A_06.CSV | 2651345 | 7072 | 2015-10-28T20:00:01.000Z to 2015-10-28T20:59:39.000Z | `b35f17c933fe90f9def19a369b73f71723ee5c3de94f89796d5fddb3b1b18201` |
| E21/V1.0/201530120_L1A_06.LBL | 2273 |  |  | `04164bd645a92fbe60d8869157bc21e861b5f07741fc68eba2b0289533831f14` |
| E21/V1.0/201530121_L1A_06.CSV | 2652699 | 7072 | 2015-10-28T21:00:11.000Z to 2015-10-28T21:59:49.000Z | `5647f497106d342637ad4a695913a46cbc403d584ffd6cb44dc3d7e8fb53ee76` |
| E21/V1.0/201530121_L1A_06.LBL | 2273 |  |  | `1d5da9c2ccff4171613456d6391e23092181122b7c502c0658da1f70fd2892a8` |
| E21/V1.0/201530122_L1A_06.CSV | 2657660 | 7072 | 2015-10-28T22:00:21.000Z to 2015-10-28T22:59:59.000Z | `fc01409057c93a0298ba5f78fb1b1054b57269dcd3d2d471b6f8a7deb4a2a0a1` |
| E21/V1.0/201530122_L1A_06.LBL | 2273 |  |  | `7752148f55725af360d352d1bc906446645c0f8b87f5dc2a25ee2172ca0bf30f` |
| E21/V1.0/201530123_L1A_06.CSV | 2629154 | 7004 | 2015-10-28T23:00:31.000Z to 2015-10-28T23:59:34.000Z | `cd0bd937e7d286b5377d0b3dfc2928faaf5b8ed6c25a557681a6110d3abfa7e2` |
| E21/V1.0/201530123_L1A_06.LBL | 2273 |  |  | `2704bd1ff0bda8f6323cad9b414ea07c2c54009446b162a13c768afa88b4373c` |
| E21/V1.0/L1A_STRUCT_06.FMT | 33898 |  | format file | `b3c76566afcedc0ce958eac15b5f688ac9e6279d9d8594ec3f3db3bf5d97ab26` |

## Appendix B. Per-file table (docs, calibration, catalog, index)

Paths relative to `data/raw/inms/docs/`. Source URL for `CO-S-INMS-3-L1A-U-Vx.0/...` = `https://pds-ppi.igpp.ucla.edu/data/` + path. `PDS_ATMOS/...` came from `https://pds-atmospheres.nmsu.edu/data_and_services/atmospheres_data/Cassini/logs/` (spaces in original names replaced by `_`), except `Cassini_Final_Rpt_2019_Vol1_INMS.pdf` (see section 1).

| path | bytes | sha256 |
|---|---:|---|
| CO-S-INMS-3-L1A-U-V1.0/AAREADME.TXT | 15800 | `c2e90a9bbdf46b181f886c02b5122f9da5b51d51c6a9cfaccb1947d78d0c672e` |
| CO-S-INMS-3-L1A-U-V1.0/CALIB/2004001_CAL_01.CSV | 17914 | `7f8d5ed5dac64133e1dcd4f444615debb80d1f5152f12b350a8a3f8c5055126f` |
| CO-S-INMS-3-L1A-U-V1.0/CALIB/2004001_CAL_01.LBL | 1562 | `e8efaa25b77838a2cc687abb3e757c8b0268e0450204541361085df1575e9450` |
| CO-S-INMS-3-L1A-U-V1.0/CALIB/CALINFO.TXT | 3360 | `c0d7e9e02cf7dddde8f8084a2241d3ebc5ccaf93e5e5b869777801dfa8062ff7` |
| CO-S-INMS-3-L1A-U-V1.0/CALIB/CAL_SUMMARY_STRUCT.FMT | 21730 | `df63e4fd5e02aff9b1ec1ef62d8f5b825cd5fe5654b0ef07a0e5b8ea8cbc8d96` |
| CO-S-INMS-3-L1A-U-V1.0/CATALOG/CATINFO.TXT | 2640 | `2ae4cf9bf746c175578ca53cd0ff036c0e7c5c49ba609a51ba15fc2972b101ca` |
| CO-S-INMS-3-L1A-U-V1.0/CATALOG/CO_INMS_INST.CAT | 39421 | `5e782c6e0edab3b8119edfd688c0f32c49002f1001e8050b4e70e93bf8636334` |
| CO-S-INMS-3-L1A-U-V1.0/CATALOG/CO_INMS_L1A_DS.CAT | 59440 | `efd974bda08ae4d7e32c4226003ece6ff703668d7118bc729df9562eaced0e1c` |
| CO-S-INMS-3-L1A-U-V1.0/CATALOG/CO_INMS_PERSON.CAT | 9559 | `a3b0a63eb05b379bc4e9777a1fa71e4be7f6dcaf2846a97dda1214cce6cfb370` |
| CO-S-INMS-3-L1A-U-V1.0/CATALOG/CO_INMS_REF.CAT | 4424 | `6c82ca9cbed22c3b8c9dd119944ef3fcf8c80d457ac9a7ab5fa5899085ace42c` |
| CO-S-INMS-3-L1A-U-V1.0/CATALOG/CO_INST_HOST.CAT | 63832 | `8e2d09439b7023af4d10531d50f22cffdfc0ae0eb56f54c1663b1b5b8f9704fc` |
| CO-S-INMS-3-L1A-U-V1.0/CATALOG/CO_MISSION.CAT | 154653 | `c4255318764c64b7526eb92f5bd396d8a0a52fd3631335dfe71588a9763df01c` |
| CO-S-INMS-3-L1A-U-V1.0/CATALOG/CO_PROJREF.CAT | 1661 | `e0791a8ca8fbb0885d5d1dcde026b89fcb8a8fe1c855e3b44ff197d6a93e3135` |
| CO-S-INMS-3-L1A-U-V1.0/CHECKSUMS.TXT | 27181332 | `7fc9233722f614fd2fee946453f7705c76a79452ffc478d3b014c6b7424274bc` |
| CO-S-INMS-3-L1A-U-V1.0/DOCUMENT/DOCINFO.TXT | 4160 | `aa8c9b8efe590d93b7a463f36868351f07dad304485ea87bbac63631a8eba9b0` |
| CO-S-INMS-3-L1A-U-V1.0/DOCUMENT/INMS_PDS_UG/INMS_PDS_UG_JUL2011.LBL | 2320 | `3528002d7943735228677ad7159fbccc64011ab7610b2c646814e32d5acf9cd0` |
| CO-S-INMS-3-L1A-U-V1.0/DOCUMENT/INMS_PDS_UG/INMS_PDS_UG_JUL2011.PDF | 616188 | `4de01e25c53de5338293c77ee420de79bd3d4010e9d0999073f4352a55c5644b` |
| CO-S-INMS-3-L1A-U-V1.0/DOCUMENT/INST_PAPER/CASSINI_INMS_INST_PAPER.LBL | 2560 | `5579a8ebad840bf5d37f44e45d79d492fff696e639592c826b81dcbf48a9e134` |
| CO-S-INMS-3-L1A-U-V1.0/DOCUMENT/INST_PAPER/CASSINI_INMS_INST_PAPER.PDF | 8478096 | `1cdf90151334336a5ffd2b10d2da9d7159103af1660572061188582216d3ac35` |
| CO-S-INMS-3-L1A-U-V1.0/DOCUMENT/TITAN_ION_UG/TITAN_ION_UG_ITAR_MAR2012.LBL | 2319 | `1072a1814365be15e8e069ab2c4edb66fd3a6c747644048a7bd87b114b222bc2` |
| CO-S-INMS-3-L1A-U-V1.0/DOCUMENT/TITAN_ION_UG/TITAN_ION_UG_ITAR_MAR2012.PDF | 2140587 | `e78060c3bac28f0a9dd19e6abba19c5e11fc2b386ac6091451ccf6fe0594e1dd` |
| CO-S-INMS-3-L1A-U-V1.0/DOCUMENT/TITAN_NEUTRALS_UG/TITAN_NEUTRALS_UG_ITAR_SEP2011.LBL | 2320 | `47864f0742bd608d8a52868eeaffb97d548e11a0847e6acc7090ad26706eae11` |
| CO-S-INMS-3-L1A-U-V1.0/DOCUMENT/TITAN_NEUTRALS_UG/TITAN_NEUTRALS_UG_ITAR_SEP2011.PDF | 3036271 | `a850500831746d854a838bfb38b43c7ef3b3d9c92742d6c60a8edccb50327769` |
| CO-S-INMS-3-L1A-U-V1.0/DOCUMENT/VOLSIS/VOLSIS.ASC | 411200 | `97bb7ee35849960ec076fbb79dcbdfda25dd6d98efa00a7bf9353daa4f3567d0` |
| CO-S-INMS-3-L1A-U-V1.0/DOCUMENT/VOLSIS/VOLSIS.DOC | 503296 | `08edc8b196697f93eab39540369ba03081e479d087dc2b5ae0d976db2c4559fa` |
| CO-S-INMS-3-L1A-U-V1.0/DOCUMENT/VOLSIS/VOLSIS.HTM | 159931 | `ce1dbe9a44c10ba081af049f31a40e8a3fd01a02b59820fed0e4ad92b9ccc2b7` |
| CO-S-INMS-3-L1A-U-V1.0/DOCUMENT/VOLSIS/VOLSIS.LBL | 6240 | `c746eb5675f5ef740d692f3f904a00b11596702100267d47dcc5e7bb0ee61c27` |
| CO-S-INMS-3-L1A-U-V1.0/DOCUMENT/VOLSIS/VOLSIS.PDF | 265674 | `857264f5d4cccedd61fb132d19dfd3bee3481dfb88fddc63c811314766e9fd88` |
| CO-S-INMS-3-L1A-U-V1.0/ERRATA.TXT | 9519 | `1a6112985a0d092c20ecb4accff76c834e3fbd7147cd37f9a6846e68b67b0257` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/EXTRINFO.TXT | 1040 | `f6dcc1a4ead5e455f0303354cdae2441a6d5d62c14e16c3dc73c17cdad602087` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/2004001_CAL_05.CSV | 10511 | `4fd3680d0dc7dc70c0c387e34c9a62c43b2246ca672ba32ca475bf66baa167c7` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/2004001_CAL_05.LBL | 2769 | `333aff388742d7ca7b84be5ef2e7741c3dd4df162cdda35c4bde13bbff8f5b18` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/20050720-CalSummary.csv | 18628 | `d0ae6a6036f40a5cd40c989da202d0a847ad3f795684df7584edb3af875d2f0e` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/AAAINFO.TXT | 1722 | `c409ef3d8085b13ee76f3a701c59a2a54af1e598dc7de0fecc48bbbb80091b39` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/AAAReleaseNotes.txt | 21893 | `2010541a0a154c233776c578b1b212db1ab635130675bdeacc11a5ad986331ee` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/AnalysisGuide.pdf | 2059796 | `c54d9eb58b54f46842956c2ad48ab4ebd81fa3af7e76e532b32e9bcbcb0884ef` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/CAL_SUMMARY_01.FMT | 27232 | `b1948f904f6ae89a7011ed7c7c0afca21272a4ece9f6312f83505f3859a41773` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/CAL_SUMMARY_02.FMT | 27781 | `fead029da931d62eb9441add608c7eff0b7c935efda4680267c5bcdd56ac55c4` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/CAL_SUMMARY_STRUCT.FMT | 27986 | `80bc47c6b70262fc2776c4f809b418c635bf51bb310c40a423bc9f2b7de9a393` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/HKG_STRUCT_01.FMT | 47324 | `e2be1fad622be1290e3dfa76ef6ce50ef88c5c7badb61157f18431b8fe940c4f` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/HKG_TEMPLATE_01.LBL | 1777 | `686382c1ec0c367ebbe66ee0e654463e0b5010abc89329d032bc91c4b089aa29` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/IIS_frame_defintions.fk | 3492 | `0779a18ff80fe95232f50fba9d6470397337da33b72d359d1f6012c8ed040ffe` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/INMS_ANALYSIS_LIBRARY.LBL | 8253 | `bace285e230a33fe2e80891e1df68d5fb246e4c8ffacfd8f1c159fe8c7bfb277` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/INMS_TEST_RESULTS.PDF | 8984587 | `b6646f0af0fc0268da8173773aee3ee0d8823ca15835b9a80ce671517118f507` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/L1A_STRUCT_05.FMT | 25885 | `05b3b476303b716053dca65b7ebda77b33a6482a8a18b239a91af901d86aa9d1` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/L1A_TEMPLATE_05.LBL | 2208 | `368054b774f8773fd6c1e998e5296fcd55d5199164966e8e085bbfd65fcd9d9f` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_add_aux_axes.pro | 7906 | `0039485f24690928bb6b4f4438e043e863df91cbaad7327e62339ec7722115b2` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_analysis_help.html | 277173 | `f11d07e18ed471aecd5dec76e5bd1d431d299acfd466b8a7fd321802d75279cc` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_auxiliary_value.pro | 5319 | `54f53d2e6efd6e069595316093443173b542eddf05c75de487f5be03b8d11702` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_build_locator.pro | 7945 | `0acf1e2e8bfbb0fb3703af240dc1a6f1e875d66b48969e45958b4294e44b8b84` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_chebyshev.pro | 2624 | `39d96fcb2a766b02e785fb8ddc7e453df71137f1014df542d68baac27c3e6ff5` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_close_windows.pro | 425 | `01c022764cc158bad84470951088dc09bcfe1cc6d73d9414e91d75d271b91819` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_compare_utc.pro | 1069 | `a7d5904d19c7c3bc3439c4cb42295bb24ebaa6fedab448487dfb74c362da0bdf` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_compute_density.pro | 6492 | `f0bb18aed2b0913ca32ae9fbc97fdeb717b019f8d74b1c3c88ef4e392525c4a9` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_compute_mean_spectra.pro | 4749 | `0107fa2e6f98cf0ffe6206b84860b16591a016c8d52e7e06a1b35350eea00cdd` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_compute_summed_spectra.pro | 4397 | `6870fba473076fb3cdc2fef6863f789f6378f055e6f488b2b4722994e6294d98` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_create_l1a_template.pro | 4134 | `bc6770c0a1a6ba23e78d931042eccf404ba5d20464537fb16917eb972bca7c8e` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_deconvolve.pro | 24479 | `bf4dadada729ce6c588c13dba2b8ff7dd5e601621cd218c8a41bca886c3fd6b9` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_define_xSpecRec.pro | 3503 | `f166636b1f1555cc59f3fefc7e2a6bcf5211712604c9e1a4c2cfb5f5263d879c` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_density_file.pro | 5494 | `5546f736e479e260f2cbdbc5f978d9371e9c7cbb1a37a34f503b182e06dcaa79` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_doy2date.pro | 2495 | `3d18a72eef40e49a683855c749d7287c8ad5113c1f2a7c0ab08078a4758fd027` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_doy2julian.pro | 1275 | `aaea26bfead22a1293305cc803d77be51a392ca814f70ddde6e2afa7fb461874` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_doy2utc.pro | 1398 | `7b4c329c34877120f42a172ca990747ab1de94a4e0725e967746933d41fced4f` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_dump_structure.pro | 3680 | `afc3858af09fbf8d92b62e4468d15b3f50df6ebf5062c9c7c91e239d595d0567` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_file_fmt_inc.pro | 260 | `83dc43af97320825ebc868387b7cfb58a4c8dfc699078c576f442702c9b39d41` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_file_format.pro | 2975 | `613965c29627e7f9d6cd83a987d1ac279692e1d531beb5160b9893a949f2fb95` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_format_time.pro | 1300 | `0dcd3ad8d74ff5241df8efe16d01156a328a614485d5a3bf5bd9b30763f980c3` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_format_time_tick.pro | 1328 | `ebfd9f32723d07eaf0f5879545651dd0f08a6b56aff5b704df2456e2ec4dc0b1` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_get_data.pro | 27542 | `0319da8bf7e3544eaa194a08f593013889897cb43d6e30f9d84e098005da41a7` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_get_series.pro | 4207 | `551d2983f89e76fa6aba11d461a9f7ac15673e0459833b6d9417e12d6fb6325f` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_get_spectra.pro | 20830 | `f209680782e9dcc30ba3de7ad38b84e6de804246a09abb7a65e6013fe0d11fb8` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_get_spice_kernels.pro | 12403 | `e29cacdb475ffeac017e253038ad9304ec58a3802d7cdb752f1540aa53ae8457` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_grid_spectra.pro | 25447 | `9300e4559a6cf82176cd311c506eb570495fffdfe6776b45fe1e43e9f2a7a980` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_hkg_labels.pro | 1592 | `0c8dc63976e7803c608b8ae2a9dd97f18015190d919e99a753941a321ad4cda7` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_idl_species_label.pro | 2269 | `6140ede1ba6d242ed5a6b258f9d9f477b05e25de22eeb96e75c8ae9f071c24ec` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_idl_type.pro | 1300 | `e3c4fc5c614d8ba2ec6328233630031603586fc7036d2e56ac69c74c11c8a0ac` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_ion_sensitivity.pro | 9217 | `dd8bc34c8078292bc48e0d01df8bac20578004eb852f18a95178c20e53313632` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_ion_transmission.pro | 2772 | `58495fd27880e3b6ee6ed0a3f37dd5f9ee0a31f987c57e45258c1a215507c43b` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_is_image.pro | 892 | `cceeb6c9a1f0ddd867f306381cf1dbad8dd5c01c90b786b1bfa826ef769f9186` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_is_publication.pro | 1200 | `64ea777dcde07d40929994c74afad2e6a0da17923b2886b4f5c14abf765f0fc1` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_kernel_list.pro | 10009 | `f1d034bd3d18e55e052482eaeb041e28f09172ec3432c486ff27c6d2dbafa968` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_l1a_files_read.pro | 777 | `527926fe4e654bc843e7247fbacc392bb7e5fa333d947356646f132a6e21a774` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_l1a_labels.pro | 1737 | `84874ccb087c63c702b2bb1ce9b849530b7d4bc74356ed8997172502337e4e2c` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_label_ticks.pro | 2868 | `dade9e0aa216dded414b9b11389a9b86b78998002c6c695769492acdc6743534` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_list_cal_species.pro | 1756 | `93ec45171c9dde258cd1400ad524968f36250fca6b9321bb4ae6ccb35bf5861b` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_list_files.pro | 1481 | `b3337f80ccd53312b56be4def21856477c36745b054fe8bc1008cd21a3d03d7e` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_make_ion_spectra.pro | 7740 | `839b65377de17563cb7d418d7b7a768d1d3cff263fc428bbedf6e3b37d6de1f5` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_make_pds_label.pro | 9537 | `24cb9d5a05bb1e8f7c817541ad5e9caf466e54faed9c37c4fd7b5ca242c4d949` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_make_profiles.pro | 7081 | `f54450f359e41018cf952e7452e6eb4a83f3afbd069d9480e478172a3fddab91` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_make_scalar.pro | 1431 | `43cf6ae4ce4d4048b6be99b46024858ed184b1dd6b6bd8e6ec426478fa04bb12` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_make_window.pro | 5959 | `97c4ac239214c15537280c0231ee0accd549ca954eb7c94b822fa1f2c91f6da0` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_mdy2doy.pro | 1111 | `c13ca4e885bb93ba28f59f68ef32f9acd19154345f8846824163b4799522333b` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_neat_ticks.pro | 11219 | `bc5a0577f49875d0d3d3265833f4ea81970041ade7a1088f374f6219fdddda68` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_parse_file_name.pro | 3436 | `9234d91f7db71949f9a3e1c5ae600c21e522ef260a643eb728a75a8f0fa69dac` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_parse_l1a_name.pro | 1327 | `03067efc15c1f8ea1fa1b68fc21b3742893a8752c6efb7aea726d9412c472b7e` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_parse_time.pro | 2082 | `e1308386907072955a5e9a785fc6f78ba01066c535e653bf291ab16b9de0f7cd` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_plot_cal.pro | 282 | `24f392b5ed0469447ce3008d12f72bdbe213f0c5e57fc6a2f6511ae0f3489b13` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_plot_cal_ptrn.pro | 12270 | `8dc227945a71d8cb78fb9737218d8efa13d061fa67a04e27fb4310ed1cce1ade` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_plot_cal_sens.pro | 13208 | `b905d9a2930172fa14a1e18a3185fe1c20126d6bca8f12da0749fc9516e35b70` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_plot_compare.pro | 15559 | `23a34ebd7b15f4d476e6861b7a64605abbdeb5a18ea32d231910b6414d3d2c86` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_plot_density_profiles.pro | 6237 | `ef9760a3481ecf5ad839a1b3bb1910a2d2669c96bb5831f30015427dca1bd721` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_plot_geom.pro | 10182 | `32bab03f447c27dab0b795b529121d2e3f35b79e92fd536145ffd24a6940b10e` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_plot_histogram.pro | 15718 | `d5782ab8c60041357e08130834bc491dff553cdcb32904c562519f95a0feb861` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_plot_hkg.pro | 9856 | `9728204427ddc3f1ec83c6fc3c927f4f287115ed5c3a7e9bff027866efc492c3` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_plot_mass_history.pro | 11932 | `a68c801423fe9bdf9b808c74dff2f3c3ee2b692901e23aed87c45fcc2c8f9425` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_plot_mass_profile.pro | 11459 | `23939e29cd1857ba389a66cf77541365813e53b7750f43c9b02a19acb197868e` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_plot_mt_line.pro | 20651 | `4fa9925db92aa18b13e9e610fc1eb5e2d75ddc0b5eeb3ba0a9c89c5bcc8c28e3` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_plot_mt_spectra.pro | 24082 | `470539eeca7fde94d645d45a8f9d2baeafabc5dbe393d6ce355db89bae8886f7` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_plot_series.pro | 14313 | `a624a8b51c270d08b5d27776d6b48d3abfcb6a761b27771c543dbcee7b75db37` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_plot_stacked_spectra.pro | 7239 | `93ac3536fc1fdc19570eebd1176e6f8b4255fcf022c11da0a496550e9351ca39` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_plot_state.pro | 14170 | `7e8d02d17042b30836b8c5d0ad8929f75c4ce96008a99202932258846c9d2255` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_post_message.pro | 6204 | `ff54b2602c71797f127446bfc1450e19cefed5ddf2ff3c0796db76fee17800e9` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_prepare_plot.pro | 22359 | `54f3dd337ec0da399ebff8681816eaa55e64d53f2e3b6a2673baefb2e8e964ef` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_purge_fmt_file.pro | 499 | `40eb75e5e1116e4fb94d6c312476fc6625f1fade9d23b7ef4a67290c9e433bbb` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_put_annotations.pro | 10347 | `96fcbaa064ce7b6b55ed40255edbfc80f1002b59605c4e79a23fd9954148ac2d` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_query_l1a.pro | 2139 | `f7b639052037722f2193e92134d5e0783af1b477db43d7d3654ccc2f2b0c10cd` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_ram_angle.pro | 1074 | `9f5d9700b666cd58b177ee2e8da0a48bcdfbda5f8ab5a0f253675fc9d3004a6a` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_ram_coefficient.pro | 2374 | `30967beead6e9b7e7f4aa4377d7ccd5011d37ce75441993a6539a70e495f7f38` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_read_cal.pro | 8966 | `0e0f61e81c28a5ec5852163e820918527baeb1b75af40d7ae600c78ed8f9c7d8` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_read_fmt_file.pro | 13559 | `7bc970238c49fefd192285c71fb4ee4ebdfd7aa7bc37ba8143127c3cc1b13c0c` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_read_jcamp.pro | 7945 | `dad8da007678d0e00491842bf28b18e8394b4a7ce2947713bc21a1f2ddec69a8` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_read_label.pro | 8401 | `df356e234d595b5463289d0894c7890c2833dc3d001e199b7663785c7662e9f6` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_reduce_qb_scan.pro | 14301 | `e0397b27eef81729d8cc3a01971cab4681fcbccbcc0df8bf4afc1aef9c49bfc7` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_reduce_ql_scan.pro | 10767 | `89766b02cff84f1332993d0f07dbe879838d62cd2621db0178719bbcfa372515` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_remove_quotes.pro | 832 | `752ce57c22d7b8b36ca7abf6e7423bfd2b394592456525063b90f7ac789ced01` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_saturn_latitude.pro | 591 | `141bfe8375917c4c30082be68a024b66fba7557dfc3d963122eb88c5ff6e9113` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_saturn_wlongitude.pro | 618 | `b407f31e07a152f9c22348759a830e686581a9c6d1ed16be5c0b1c96ed7c0f03` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_select_cal.pro | 5704 | `5bcc5532a372f78128c1cf00d465af64bdc156e8cc607d2d6eee0a9aeb5eee04` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_set_charsize.pro | 577 | `326996cc065faa420014cd3687565e72cb6a2b142537d4672f61ef8e6f208f51` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_spectra_aux_values.pro | 4533 | `3c646431c6f6932a9280aa208f583a41d0a7b15c855da455271752641f1b1178` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_spectra_calculations.pro | 8757 | `748b8d7103ec62ad3a766b88d6790a292957f6d126f5a29fd46792d21c2521af` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_ss_position.pro | 3882 | `d2a3cbb7eaae1e1e2db57bc4725aaec859c99a80c7b73bd02e323c81458d11e5` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_subtract_background.pro | 2262 | `b376a170b7d75fcdf02ed76acd8a028d2f7759c9d37065df64f84d8a12c25f00` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_svd_solve.pro | 8597 | `0979703ccbf093e6a2729c0c5f48b43df6485f07957ef5724f015137209eef6f` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_tabulate_spectra.pro | 3305 | `3a93d9d82e803110bd7431468116985ba9499b6c7bc2d9f88432d0f2a9c0bdf2` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_test.pro | 5634 | `99caaeac6ab09b7a7eb75e8a4ab33df28eaca34d69f00ba1586461b8334d933c` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_utc2date.pro | 1158 | `38d61187606bb3823e626f3cd602f9f335d8b119fc35b2b8d14011d1001ad11d` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_utc_increment.pro | 2638 | `06559adfc32e88cc8aa31a2ff747b3ed9913794964588441efc0aa0e242c3e3e` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_validate_cal_data.pro | 1026 | `daa38677178e4c3144c300921cfd6853e3b24aac7711eb15fb6b0a34780d615c` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_validate_hkg_data.pro | 1049 | `a674741a259bbeb5046c0aeeb229333b3b9184931c2184e6fac3fb1f2222a2fd` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_validate_l1a_data.pro | 1024 | `0029a6b91d042d8149be3d15863a2d1d5db8acbf29feff872782d1d958336c42` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_validate_spectra_data.pro | 1026 | `2ac43c0b6f346f252149dd317ba4ab58d020c923730c826eca85f3907b7df23a` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_validate_time.pro | 2426 | `a0a78c915ec7d46ca38a9a43d1a6de6232717f50a09640833599d07afa695dad` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_weighted_mean.pro | 1663 | `95a85639277c359e0d649ea71dd43fda8f1cb7b4157f6284218590cb53396822` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/inms_write_image.pro | 3899 | `6c31e16508b7a699e41585d805e1d3f3de7808ace6506a83925397149aac9e1c` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/l_getdim.pro | 1786 | `ef3f0ef1273be6731e3104620a382577c7116fca062b7ef3749bf8f5be2ab419` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/sprl_color_triad.pro | 2277 | `b1c3bc703d297ca38b4ed7a54d02d42a0b1c08f6f895e0b03fceb0b81e327b31` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/sprl_colorplot.pro | 18340 | `b5428300901a5b24a36f1aca3198385cf7d7444bd587bd5b043889e3a4104133` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/sprl_create_list.pro | 1121 | `a33688e50a635fe81ab1d599c7f17019d81dd8ff82f11783e1a5355ed1824cf8` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/sprl_cvt_jdate_mdy.pro | 1435 | `e51fd03e220d53665a58607bbb55e1b1239ae16394ebc73145979df09fb21563` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/sprl_cvt_jdate_odate.pro | 2479 | `9f6d16aba0932bdf28f9d4de727d67694cdb6cf6317441f354188b2a0b9d77f6` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/sprl_cvt_jtime_tod.pro | 1005 | `15db3cf902106230490d701803c4c7a23e3a9872c6604a86f0c5aa4550a1845e` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/sprl_cvt_odate_jdate.pro | 2571 | `bb0abceb3aaed4460abcba1940f33ef0f44cec20a636da15af80f8ead0663b94` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/sprl_date_plotted.pro | 1756 | `889a8a0512939601949372dd266e219c27684e01782d4e1f4e154250c0b4605f` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/sprl_discrete_color_list.pro | 7080 | `7794593d119e212164b0be763817acc09d804ddaadaf593be7a1971366723626` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/sprl_draw_flag.pro | 2485 | `45bf2c4edbfc7f6b780d1b7a7c61be6abc5baab9f9f51c05797dc2668578e294` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/sprl_draw_scale.pro | 4742 | `762f163337a176bb9a3204b9987fff3ac1964a866fa3278d62356e7ff5c48ef1` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/sprl_error_plot.pro | 7395 | `cdef47e288599666e74cdb3174437ab43651f6a88abad8ed96f929b9b524518a` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/sprl_find_color.pro | 9766 | `d9a236d6ce8d5c5dceb6f1493e902808a4ff01f3cf847e0c128dc3404e926ac3` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/sprl_is_decomposed.pro | 740 | `7b8e2a74e3f86e27df002b8e1aada82865533b0469cffe106863750599cadb85` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/sprl_isnumeric.pro | 1604 | `702f7132b3fbfe6c7052b00be4863db0914fd827e04e624ccfc75fe99cd36d17` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/sprl_load_colors.pro | 13063 | `b31358215e0c077e0bad0aee20ea4852390c796e47590ddf6e0f50284b060978` |
| CO-S-INMS-3-L1A-U-V1.0/EXTRAS/SOFTWARE/sprl_plot_sym.pro | 2197 | `e7b33f520a5ccf0c97b29a1356c985fb6d459d30614448f53fee931be05272da` |
| CO-S-INMS-3-L1A-U-V1.0/INDEX/INDEX.LBL | 9200 | `99f9b8205abb539d8a71d71b34acb296d7883d36220cb08dd8847e2b7abccc77` |
| CO-S-INMS-3-L1A-U-V1.0/INDEX/INDEX.TAB | 22664944 | `0229edffcb4546503c159fdfe80045f15640410af9f2bf3d5a85e308abfde8ff` |
| CO-S-INMS-3-L1A-U-V1.0/INDEX/INDXINFO.TXT | 1343 | `6f0b844377edfd6761d8a8938ce571989757974f5e37865034b1c307a95905df` |
| CO-S-INMS-3-L1A-U-V1.0/VOLDESC.CAT | 5600 | `540ebcce6baecc4717b63138514c34cb45c4ab0fb77644ac9bc1c6c5e2d1a971` |
| CO-S-INMS-3-L1A-U-V2.0/AAREADME.TXT | 12166 | `a161018d81a7bdfbe4fd5f08b4afabe5cf95fd2622574d4d1de76a79af96d1b3` |
| CO-S-INMS-3-L1A-U-V2.0/CALIB/2004001_CAL_01.CSV | 17914 | `7f8d5ed5dac64133e1dcd4f444615debb80d1f5152f12b350a8a3f8c5055126f` |
| CO-S-INMS-3-L1A-U-V2.0/CALIB/2004001_CAL_01.LBL | 1562 | `e8efaa25b77838a2cc687abb3e757c8b0268e0450204541361085df1575e9450` |
| CO-S-INMS-3-L1A-U-V2.0/CALIB/CALINFO.TXT | 3360 | `c0d7e9e02cf7dddde8f8084a2241d3ebc5ccaf93e5e5b869777801dfa8062ff7` |
| CO-S-INMS-3-L1A-U-V2.0/CALIB/CAL_SUMMARY_STRUCT.FMT | 21730 | `df63e4fd5e02aff9b1ec1ef62d8f5b825cd5fe5654b0ef07a0e5b8ea8cbc8d96` |
| CO-S-INMS-3-L1A-U-V2.0/CATALOG/CATINFO.TXT | 2640 | `2d81a1eb4f769fdb45ce6fc8b295d3a3c41cec872430fc9cc483c0e0fa97d5fd` |
| CO-S-INMS-3-L1A-U-V2.0/CATALOG/CO_INMS_INST.CAT | 39421 | `5e782c6e0edab3b8119edfd688c0f32c49002f1001e8050b4e70e93bf8636334` |
| CO-S-INMS-3-L1A-U-V2.0/CATALOG/CO_INMS_L1A_DS.CAT | 64720 | `28cc3592483f5ebd8e4754458a3dedba9f51942d8ffddfae4c0c1a28a8decdfd` |
| CO-S-INMS-3-L1A-U-V2.0/CATALOG/CO_INMS_PERSON.CAT | 9559 | `b493ee274d48bd985bcb0923f1ef4dac2a2a8dd363a4c7914467be841c9353bb` |
| CO-S-INMS-3-L1A-U-V2.0/CATALOG/CO_INMS_REF.CAT | 4424 | `6c82ca9cbed22c3b8c9dd119944ef3fcf8c80d457ac9a7ab5fa5899085ace42c` |
| CO-S-INMS-3-L1A-U-V2.0/CATALOG/CO_INST_HOST.CAT | 63832 | `8e2d09439b7023af4d10531d50f22cffdfc0ae0eb56f54c1663b1b5b8f9704fc` |
| CO-S-INMS-3-L1A-U-V2.0/CATALOG/CO_MISSION.CAT | 154653 | `c4255318764c64b7526eb92f5bd396d8a0a52fd3631335dfe71588a9763df01c` |
| CO-S-INMS-3-L1A-U-V2.0/CATALOG/CO_PROJREF.CAT | 1661 | `e0791a8ca8fbb0885d5d1dcde026b89fcb8a8fe1c855e3b44ff197d6a93e3135` |
| CO-S-INMS-3-L1A-U-V2.0/DOCUMENT/DOCINFO.TXT | 4400 | `d6bb679685191cf3d3e07a30d4f9c8bbdb70210c7cd8426b88eacd46f7e06b83` |
| CO-S-INMS-3-L1A-U-V2.0/DOCUMENT/INMS_PDS_UG/INMS_PDS_UG_JUL2011.LBL | 2400 | `b60f3de186329c32fbafc11bf3830319fefadf98ab7846db1f046b11b97a037c` |
| CO-S-INMS-3-L1A-U-V2.0/DOCUMENT/INMS_PDS_UG/INMS_PDS_UG_JUL2011.PDF | 616188 | `4de01e25c53de5338293c77ee420de79bd3d4010e9d0999073f4352a55c5644b` |
| CO-S-INMS-3-L1A-U-V2.0/DOCUMENT/INST_PAPER/CASSINI_INMS_INST_PAPER.LBL | 2480 | `dc5fca8e54452ebff705ec8f3f45ebd031d1dd10c107c45c710367d017b0ebca` |
| CO-S-INMS-3-L1A-U-V2.0/DOCUMENT/INST_PAPER/CASSINI_INMS_INST_PAPER.PDF | 8478096 | `1cdf90151334336a5ffd2b10d2da9d7159103af1660572061188582216d3ac35` |
| CO-S-INMS-3-L1A-U-V2.0/DOCUMENT/SATELLITE_OBSERVATIONS/SATELLITE_OBSERVATIONS.LBL | 2080 | `73d0a57c8a6dc325268ba3ce7b0f2d9719a6b4ca7e9bb9d40cf6edd83200832e` |
| CO-S-INMS-3-L1A-U-V2.0/DOCUMENT/SATELLITE_OBSERVATIONS/SATELLITE_OBSERVATIONS.PDF | 100104 | `0228d592891efc905ef056fac32733911dcec21f3c9302499f88e6fb2797fb41` |
| CO-S-INMS-3-L1A-U-V2.0/DOCUMENT/TITAN_ION_UG/TITAN_ION_UG_ITAR_MAR2012.LBL | 2400 | `3638422df6fbf60a4585e24d70b97c20fd89911050067e28c965a3ce88d1f94c` |
| CO-S-INMS-3-L1A-U-V2.0/DOCUMENT/TITAN_ION_UG/TITAN_ION_UG_ITAR_MAR2012.PDF | 2140587 | `e78060c3bac28f0a9dd19e6abba19c5e11fc2b386ac6091451ccf6fe0594e1dd` |
| CO-S-INMS-3-L1A-U-V2.0/DOCUMENT/TITAN_NEUTRALS_UG/TITAN_NEUTRALS_UG_ITAR_SEP2011.LBL | 2402 | `c91120e9c107ddf8466bdd4d2cd9ac4b5b9126e009ac7e645341376cfff7228a` |
| CO-S-INMS-3-L1A-U-V2.0/DOCUMENT/TITAN_NEUTRALS_UG/TITAN_NEUTRALS_UG_ITAR_SEP2011.PDF | 3036271 | `a850500831746d854a838bfb38b43c7ef3b3d9c92742d6c60a8edccb50327769` |
| CO-S-INMS-3-L1A-U-V2.0/DOCUMENT/VOLSIS/VOLSIS.ASC | 411200 | `97bb7ee35849960ec076fbb79dcbdfda25dd6d98efa00a7bf9353daa4f3567d0` |
| CO-S-INMS-3-L1A-U-V2.0/DOCUMENT/VOLSIS/VOLSIS.DOC | 503296 | `08edc8b196697f93eab39540369ba03081e479d087dc2b5ae0d976db2c4559fa` |
| CO-S-INMS-3-L1A-U-V2.0/DOCUMENT/VOLSIS/VOLSIS.HTM | 159931 | `ce1dbe9a44c10ba081af049f31a40e8a3fd01a02b59820fed0e4ad92b9ccc2b7` |
| CO-S-INMS-3-L1A-U-V2.0/DOCUMENT/VOLSIS/VOLSIS.LBL | 6240 | `c746eb5675f5ef740d692f3f904a00b11596702100267d47dcc5e7bb0ee61c27` |
| CO-S-INMS-3-L1A-U-V2.0/DOCUMENT/VOLSIS/VOLSIS.PDF | 265674 | `857264f5d4cccedd61fb132d19dfd3bee3481dfb88fddc63c811314766e9fd88` |
| CO-S-INMS-3-L1A-U-V2.0/ERRATA.TXT | 8216 | `448066244b5b42c3717982b340bde60344c9a20bddfd5d0d88c63238376781da` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/EXTRINFO.TXT | 1040 | `f6dcc1a4ead5e455f0303354cdae2441a6d5d62c14e16c3dc73c17cdad602087` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/2004001_CAL_05.CSV | 10511 | `4fd3680d0dc7dc70c0c387e34c9a62c43b2246ca672ba32ca475bf66baa167c7` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/2004001_CAL_05.LBL | 2769 | `333aff388742d7ca7b84be5ef2e7741c3dd4df162cdda35c4bde13bbff8f5b18` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/20050720-CalSummary.csv | 18628 | `d0ae6a6036f40a5cd40c989da202d0a847ad3f795684df7584edb3af875d2f0e` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/AAAINFO.TXT | 1722 | `c409ef3d8085b13ee76f3a701c59a2a54af1e598dc7de0fecc48bbbb80091b39` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/AAAReleaseNotes.txt | 21893 | `2010541a0a154c233776c578b1b212db1ab635130675bdeacc11a5ad986331ee` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/AnalysisGuide.pdf | 2059796 | `c54d9eb58b54f46842956c2ad48ab4ebd81fa3af7e76e532b32e9bcbcb0884ef` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/CAL_SUMMARY_01.FMT | 27232 | `b1948f904f6ae89a7011ed7c7c0afca21272a4ece9f6312f83505f3859a41773` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/CAL_SUMMARY_02.FMT | 27781 | `fead029da931d62eb9441add608c7eff0b7c935efda4680267c5bcdd56ac55c4` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/CAL_SUMMARY_STRUCT.FMT | 27986 | `80bc47c6b70262fc2776c4f809b418c635bf51bb310c40a423bc9f2b7de9a393` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/HKG_STRUCT_01.FMT | 47324 | `e2be1fad622be1290e3dfa76ef6ce50ef88c5c7badb61157f18431b8fe940c4f` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/HKG_TEMPLATE_01.LBL | 1777 | `686382c1ec0c367ebbe66ee0e654463e0b5010abc89329d032bc91c4b089aa29` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/IIS_frame_defintions.fk | 3492 | `0779a18ff80fe95232f50fba9d6470397337da33b72d359d1f6012c8ed040ffe` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/INMS_ANALYSIS_LIBRARY.LBL | 8253 | `bace285e230a33fe2e80891e1df68d5fb246e4c8ffacfd8f1c159fe8c7bfb277` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/INMS_TEST_RESULTS.PDF | 8984587 | `b6646f0af0fc0268da8173773aee3ee0d8823ca15835b9a80ce671517118f507` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/L1A_STRUCT_05.FMT | 25885 | `05b3b476303b716053dca65b7ebda77b33a6482a8a18b239a91af901d86aa9d1` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/L1A_TEMPLATE_05.LBL | 2208 | `368054b774f8773fd6c1e998e5296fcd55d5199164966e8e085bbfd65fcd9d9f` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_add_aux_axes.pro | 7906 | `0039485f24690928bb6b4f4438e043e863df91cbaad7327e62339ec7722115b2` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_analysis_help.html | 277173 | `f11d07e18ed471aecd5dec76e5bd1d431d299acfd466b8a7fd321802d75279cc` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_auxiliary_value.pro | 5319 | `54f53d2e6efd6e069595316093443173b542eddf05c75de487f5be03b8d11702` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_build_locator.pro | 7945 | `0acf1e2e8bfbb0fb3703af240dc1a6f1e875d66b48969e45958b4294e44b8b84` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_chebyshev.pro | 2624 | `39d96fcb2a766b02e785fb8ddc7e453df71137f1014df542d68baac27c3e6ff5` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_close_windows.pro | 425 | `01c022764cc158bad84470951088dc09bcfe1cc6d73d9414e91d75d271b91819` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_compare_utc.pro | 1069 | `a7d5904d19c7c3bc3439c4cb42295bb24ebaa6fedab448487dfb74c362da0bdf` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_compute_density.pro | 6492 | `f0bb18aed2b0913ca32ae9fbc97fdeb717b019f8d74b1c3c88ef4e392525c4a9` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_compute_mean_spectra.pro | 4749 | `0107fa2e6f98cf0ffe6206b84860b16591a016c8d52e7e06a1b35350eea00cdd` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_compute_summed_spectra.pro | 4397 | `6870fba473076fb3cdc2fef6863f789f6378f055e6f488b2b4722994e6294d98` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_create_l1a_template.pro | 4134 | `bc6770c0a1a6ba23e78d931042eccf404ba5d20464537fb16917eb972bca7c8e` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_deconvolve.pro | 24479 | `bf4dadada729ce6c588c13dba2b8ff7dd5e601621cd218c8a41bca886c3fd6b9` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_define_xSpecRec.pro | 3503 | `f166636b1f1555cc59f3fefc7e2a6bcf5211712604c9e1a4c2cfb5f5263d879c` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_density_file.pro | 5494 | `5546f736e479e260f2cbdbc5f978d9371e9c7cbb1a37a34f503b182e06dcaa79` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_doy2date.pro | 2495 | `3d18a72eef40e49a683855c749d7287c8ad5113c1f2a7c0ab08078a4758fd027` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_doy2julian.pro | 1275 | `aaea26bfead22a1293305cc803d77be51a392ca814f70ddde6e2afa7fb461874` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_doy2utc.pro | 1398 | `7b4c329c34877120f42a172ca990747ab1de94a4e0725e967746933d41fced4f` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_dump_structure.pro | 3680 | `afc3858af09fbf8d92b62e4468d15b3f50df6ebf5062c9c7c91e239d595d0567` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_file_fmt_inc.pro | 260 | `83dc43af97320825ebc868387b7cfb58a4c8dfc699078c576f442702c9b39d41` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_file_format.pro | 2975 | `613965c29627e7f9d6cd83a987d1ac279692e1d531beb5160b9893a949f2fb95` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_format_time.pro | 1300 | `0dcd3ad8d74ff5241df8efe16d01156a328a614485d5a3bf5bd9b30763f980c3` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_format_time_tick.pro | 1328 | `ebfd9f32723d07eaf0f5879545651dd0f08a6b56aff5b704df2456e2ec4dc0b1` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_get_data.pro | 27542 | `0319da8bf7e3544eaa194a08f593013889897cb43d6e30f9d84e098005da41a7` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_get_series.pro | 4207 | `551d2983f89e76fa6aba11d461a9f7ac15673e0459833b6d9417e12d6fb6325f` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_get_spectra.pro | 20830 | `f209680782e9dcc30ba3de7ad38b84e6de804246a09abb7a65e6013fe0d11fb8` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_get_spice_kernels.pro | 12403 | `e29cacdb475ffeac017e253038ad9304ec58a3802d7cdb752f1540aa53ae8457` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_grid_spectra.pro | 25447 | `9300e4559a6cf82176cd311c506eb570495fffdfe6776b45fe1e43e9f2a7a980` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_hkg_labels.pro | 1592 | `0c8dc63976e7803c608b8ae2a9dd97f18015190d919e99a753941a321ad4cda7` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_idl_species_label.pro | 2269 | `6140ede1ba6d242ed5a6b258f9d9f477b05e25de22eeb96e75c8ae9f071c24ec` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_idl_type.pro | 1300 | `e3c4fc5c614d8ba2ec6328233630031603586fc7036d2e56ac69c74c11c8a0ac` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_ion_sensitivity.pro | 9217 | `dd8bc34c8078292bc48e0d01df8bac20578004eb852f18a95178c20e53313632` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_ion_transmission.pro | 2772 | `58495fd27880e3b6ee6ed0a3f37dd5f9ee0a31f987c57e45258c1a215507c43b` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_is_image.pro | 892 | `cceeb6c9a1f0ddd867f306381cf1dbad8dd5c01c90b786b1bfa826ef769f9186` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_is_publication.pro | 1200 | `64ea777dcde07d40929994c74afad2e6a0da17923b2886b4f5c14abf765f0fc1` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_kernel_list.pro | 10009 | `f1d034bd3d18e55e052482eaeb041e28f09172ec3432c486ff27c6d2dbafa968` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_l1a_files_read.pro | 777 | `527926fe4e654bc843e7247fbacc392bb7e5fa333d947356646f132a6e21a774` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_l1a_labels.pro | 1737 | `84874ccb087c63c702b2bb1ce9b849530b7d4bc74356ed8997172502337e4e2c` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_label_ticks.pro | 2868 | `dade9e0aa216dded414b9b11389a9b86b78998002c6c695769492acdc6743534` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_list_cal_species.pro | 1756 | `93ec45171c9dde258cd1400ad524968f36250fca6b9321bb4ae6ccb35bf5861b` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_list_files.pro | 1481 | `b3337f80ccd53312b56be4def21856477c36745b054fe8bc1008cd21a3d03d7e` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_make_ion_spectra.pro | 7740 | `839b65377de17563cb7d418d7b7a768d1d3cff263fc428bbedf6e3b37d6de1f5` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_make_pds_label.pro | 9537 | `24cb9d5a05bb1e8f7c817541ad5e9caf466e54faed9c37c4fd7b5ca242c4d949` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_make_profiles.pro | 7081 | `f54450f359e41018cf952e7452e6eb4a83f3afbd069d9480e478172a3fddab91` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_make_scalar.pro | 1431 | `43cf6ae4ce4d4048b6be99b46024858ed184b1dd6b6bd8e6ec426478fa04bb12` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_make_window.pro | 5959 | `97c4ac239214c15537280c0231ee0accd549ca954eb7c94b822fa1f2c91f6da0` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_mdy2doy.pro | 1111 | `c13ca4e885bb93ba28f59f68ef32f9acd19154345f8846824163b4799522333b` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_neat_ticks.pro | 11219 | `bc5a0577f49875d0d3d3265833f4ea81970041ade7a1088f374f6219fdddda68` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_parse_file_name.pro | 3436 | `9234d91f7db71949f9a3e1c5ae600c21e522ef260a643eb728a75a8f0fa69dac` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_parse_l1a_name.pro | 1327 | `03067efc15c1f8ea1fa1b68fc21b3742893a8752c6efb7aea726d9412c472b7e` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_parse_time.pro | 2082 | `e1308386907072955a5e9a785fc6f78ba01066c535e653bf291ab16b9de0f7cd` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_plot_cal.pro | 282 | `24f392b5ed0469447ce3008d12f72bdbe213f0c5e57fc6a2f6511ae0f3489b13` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_plot_cal_ptrn.pro | 12270 | `8dc227945a71d8cb78fb9737218d8efa13d061fa67a04e27fb4310ed1cce1ade` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_plot_cal_sens.pro | 13208 | `b905d9a2930172fa14a1e18a3185fe1c20126d6bca8f12da0749fc9516e35b70` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_plot_compare.pro | 15559 | `23a34ebd7b15f4d476e6861b7a64605abbdeb5a18ea32d231910b6414d3d2c86` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_plot_density_profiles.pro | 6237 | `ef9760a3481ecf5ad839a1b3bb1910a2d2669c96bb5831f30015427dca1bd721` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_plot_geom.pro | 10182 | `32bab03f447c27dab0b795b529121d2e3f35b79e92fd536145ffd24a6940b10e` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_plot_histogram.pro | 15718 | `d5782ab8c60041357e08130834bc491dff553cdcb32904c562519f95a0feb861` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_plot_hkg.pro | 9856 | `9728204427ddc3f1ec83c6fc3c927f4f287115ed5c3a7e9bff027866efc492c3` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_plot_mass_history.pro | 11932 | `a68c801423fe9bdf9b808c74dff2f3c3ee2b692901e23aed87c45fcc2c8f9425` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_plot_mass_profile.pro | 11459 | `23939e29cd1857ba389a66cf77541365813e53b7750f43c9b02a19acb197868e` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_plot_mt_line.pro | 20651 | `4fa9925db92aa18b13e9e610fc1eb5e2d75ddc0b5eeb3ba0a9c89c5bcc8c28e3` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_plot_mt_spectra.pro | 24082 | `470539eeca7fde94d645d45a8f9d2baeafabc5dbe393d6ce355db89bae8886f7` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_plot_series.pro | 14313 | `a624a8b51c270d08b5d27776d6b48d3abfcb6a761b27771c543dbcee7b75db37` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_plot_stacked_spectra.pro | 7239 | `93ac3536fc1fdc19570eebd1176e6f8b4255fcf022c11da0a496550e9351ca39` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_plot_state.pro | 14170 | `7e8d02d17042b30836b8c5d0ad8929f75c4ce96008a99202932258846c9d2255` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_post_message.pro | 6204 | `ff54b2602c71797f127446bfc1450e19cefed5ddf2ff3c0796db76fee17800e9` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_prepare_plot.pro | 22359 | `54f3dd337ec0da399ebff8681816eaa55e64d53f2e3b6a2673baefb2e8e964ef` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_purge_fmt_file.pro | 499 | `40eb75e5e1116e4fb94d6c312476fc6625f1fade9d23b7ef4a67290c9e433bbb` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_put_annotations.pro | 10347 | `96fcbaa064ce7b6b55ed40255edbfc80f1002b59605c4e79a23fd9954148ac2d` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_query_l1a.pro | 2139 | `f7b639052037722f2193e92134d5e0783af1b477db43d7d3654ccc2f2b0c10cd` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_ram_angle.pro | 1074 | `9f5d9700b666cd58b177ee2e8da0a48bcdfbda5f8ab5a0f253675fc9d3004a6a` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_ram_coefficient.pro | 2374 | `30967beead6e9b7e7f4aa4377d7ccd5011d37ce75441993a6539a70e495f7f38` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_read_cal.pro | 8966 | `0e0f61e81c28a5ec5852163e820918527baeb1b75af40d7ae600c78ed8f9c7d8` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_read_fmt_file.pro | 13559 | `7bc970238c49fefd192285c71fb4ee4ebdfd7aa7bc37ba8143127c3cc1b13c0c` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_read_jcamp.pro | 7945 | `dad8da007678d0e00491842bf28b18e8394b4a7ce2947713bc21a1f2ddec69a8` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_read_label.pro | 8401 | `df356e234d595b5463289d0894c7890c2833dc3d001e199b7663785c7662e9f6` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_reduce_qb_scan.pro | 14301 | `e0397b27eef81729d8cc3a01971cab4681fcbccbcc0df8bf4afc1aef9c49bfc7` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_reduce_ql_scan.pro | 10767 | `89766b02cff84f1332993d0f07dbe879838d62cd2621db0178719bbcfa372515` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_remove_quotes.pro | 832 | `752ce57c22d7b8b36ca7abf6e7423bfd2b394592456525063b90f7ac789ced01` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_saturn_latitude.pro | 591 | `141bfe8375917c4c30082be68a024b66fba7557dfc3d963122eb88c5ff6e9113` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_saturn_wlongitude.pro | 618 | `b407f31e07a152f9c22348759a830e686581a9c6d1ed16be5c0b1c96ed7c0f03` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_select_cal.pro | 5704 | `5bcc5532a372f78128c1cf00d465af64bdc156e8cc607d2d6eee0a9aeb5eee04` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_set_charsize.pro | 577 | `326996cc065faa420014cd3687565e72cb6a2b142537d4672f61ef8e6f208f51` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_spectra_aux_values.pro | 4533 | `3c646431c6f6932a9280aa208f583a41d0a7b15c855da455271752641f1b1178` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_spectra_calculations.pro | 8757 | `748b8d7103ec62ad3a766b88d6790a292957f6d126f5a29fd46792d21c2521af` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_ss_position.pro | 3882 | `d2a3cbb7eaae1e1e2db57bc4725aaec859c99a80c7b73bd02e323c81458d11e5` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_subtract_background.pro | 2262 | `b376a170b7d75fcdf02ed76acd8a028d2f7759c9d37065df64f84d8a12c25f00` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_svd_solve.pro | 8597 | `0979703ccbf093e6a2729c0c5f48b43df6485f07957ef5724f015137209eef6f` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_tabulate_spectra.pro | 3305 | `3a93d9d82e803110bd7431468116985ba9499b6c7bc2d9f88432d0f2a9c0bdf2` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_test.pro | 5634 | `99caaeac6ab09b7a7eb75e8a4ab33df28eaca34d69f00ba1586461b8334d933c` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_utc2date.pro | 1158 | `38d61187606bb3823e626f3cd602f9f335d8b119fc35b2b8d14011d1001ad11d` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_utc_increment.pro | 2638 | `06559adfc32e88cc8aa31a2ff747b3ed9913794964588441efc0aa0e242c3e3e` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_validate_cal_data.pro | 1026 | `daa38677178e4c3144c300921cfd6853e3b24aac7711eb15fb6b0a34780d615c` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_validate_hkg_data.pro | 1049 | `a674741a259bbeb5046c0aeeb229333b3b9184931c2184e6fac3fb1f2222a2fd` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_validate_l1a_data.pro | 1024 | `0029a6b91d042d8149be3d15863a2d1d5db8acbf29feff872782d1d958336c42` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_validate_spectra_data.pro | 1026 | `2ac43c0b6f346f252149dd317ba4ab58d020c923730c826eca85f3907b7df23a` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_validate_time.pro | 2426 | `a0a78c915ec7d46ca38a9a43d1a6de6232717f50a09640833599d07afa695dad` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_weighted_mean.pro | 1663 | `95a85639277c359e0d649ea71dd43fda8f1cb7b4157f6284218590cb53396822` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/inms_write_image.pro | 3899 | `6c31e16508b7a699e41585d805e1d3f3de7808ace6506a83925397149aac9e1c` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/l_getdim.pro | 1786 | `ef3f0ef1273be6731e3104620a382577c7116fca062b7ef3749bf8f5be2ab419` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/sprl_color_triad.pro | 2277 | `b1c3bc703d297ca38b4ed7a54d02d42a0b1c08f6f895e0b03fceb0b81e327b31` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/sprl_colorplot.pro | 18340 | `b5428300901a5b24a36f1aca3198385cf7d7444bd587bd5b043889e3a4104133` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/sprl_create_list.pro | 1121 | `a33688e50a635fe81ab1d599c7f17019d81dd8ff82f11783e1a5355ed1824cf8` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/sprl_cvt_jdate_mdy.pro | 1435 | `e51fd03e220d53665a58607bbb55e1b1239ae16394ebc73145979df09fb21563` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/sprl_cvt_jdate_odate.pro | 2479 | `9f6d16aba0932bdf28f9d4de727d67694cdb6cf6317441f354188b2a0b9d77f6` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/sprl_cvt_jtime_tod.pro | 1005 | `15db3cf902106230490d701803c4c7a23e3a9872c6604a86f0c5aa4550a1845e` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/sprl_cvt_odate_jdate.pro | 2571 | `bb0abceb3aaed4460abcba1940f33ef0f44cec20a636da15af80f8ead0663b94` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/sprl_date_plotted.pro | 1756 | `889a8a0512939601949372dd266e219c27684e01782d4e1f4e154250c0b4605f` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/sprl_discrete_color_list.pro | 7080 | `7794593d119e212164b0be763817acc09d804ddaadaf593be7a1971366723626` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/sprl_draw_flag.pro | 2485 | `45bf2c4edbfc7f6b780d1b7a7c61be6abc5baab9f9f51c05797dc2668578e294` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/sprl_draw_scale.pro | 4742 | `762f163337a176bb9a3204b9987fff3ac1964a866fa3278d62356e7ff5c48ef1` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/sprl_error_plot.pro | 7395 | `cdef47e288599666e74cdb3174437ab43651f6a88abad8ed96f929b9b524518a` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/sprl_find_color.pro | 9766 | `d9a236d6ce8d5c5dceb6f1493e902808a4ff01f3cf847e0c128dc3404e926ac3` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/sprl_is_decomposed.pro | 740 | `7b8e2a74e3f86e27df002b8e1aada82865533b0469cffe106863750599cadb85` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/sprl_isnumeric.pro | 1604 | `702f7132b3fbfe6c7052b00be4863db0914fd827e04e624ccfc75fe99cd36d17` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/sprl_load_colors.pro | 13063 | `b31358215e0c077e0bad0aee20ea4852390c796e47590ddf6e0f50284b060978` |
| CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/sprl_plot_sym.pro | 2197 | `e7b33f520a5ccf0c97b29a1356c985fb6d459d30614448f53fee931be05272da` |
| CO-S-INMS-3-L1A-U-V2.0/INDEX/INDEX.LBL | 9200 | `f4f8e00e44759be1e4be6ff39b49d17c630c2f5bed5c87a61e05efd00ab68f1d` |
| CO-S-INMS-3-L1A-U-V2.0/INDEX/INDEX.TAB | 19914660 | `d57aa9f2c5a6cb996cd8ea048b9d99d80c931b4fa83ad7760b7a072198b792f0` |
| CO-S-INMS-3-L1A-U-V2.0/INDEX/INDXINFO.TXT | 1343 | `8b0a2ec631f39b65fb32e28da63280a73c9c25777b547602138717d5e16cfa64` |
| CO-S-INMS-3-L1A-U-V2.0/VOLDESC.CAT | 5600 | `407dda07cff3f613b8aeceb8fd8de8d37e5ac214ce2d2eb1474a14c222ecb8b4` |
| PDS_ATMOS/0890074-INMS_Flight_Software_Activities_2000-2006-a.pdf | 120800 | `3654d1e955dfe61e70d8acdc2273623c97692cf463e69caf9e4c7eb8f3a3f95d` |
| PDS_ATMOS/Cassini_Final_Rpt_2019_Vol1_INMS.pdf | 9982688 | `bdf9fb23c9f1492b06dde341c319f64bb592c7b0a2b2b7982bb4f6be9816611b` |
| PDS_ATMOS/INMS_SIS-a.pdf | 443059 | `2b9fdd87ae1af4707cad53248c763a3c00fc8bc3f01de3c7cca2fe26d5edc514` |
| PDS_ATMOS/InmsAnalysisGuide-a.pdf | 1584015 | `5fd5ac7d1a3e32ac97a6e4f51019ad195764f00b629a12814675a8c23b79d586` |
| PDS_ATMOS/Table_of_INMS_Satelite_Observations.csv | 11034 | `e46dd0eda40feba4218df97cf959406be64c449c1f2b7c00a2f2c1c34be4d69e` |
