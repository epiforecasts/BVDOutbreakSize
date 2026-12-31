# Observation data

This directory is the single source of truth for the observations the analysis conditions on.
`load_observations()` (in `src/BVDOutbreakSize.jl`) reads it.
Nothing in the model hardcodes counts.
The nightly data-update routine follows `DAILY_UPDATE.md` in this directory, which points back here for how to read a report.

## Files

| File | What it is |
|---|---|
| `observations.toml` | The manifest the model loads. Every stream is a value or a dated `dates`/`values` history plus a prose `source =` citation. Edit this to advance the analysis. |
| `insp_sitrep_scanned.csv` | Our own direct scan of the INSP SitRep PDFs, one row per report (`date de rapportage`), with a free-text `notes` column recording the headline tiles, laboratory section and table figures. The audit trail behind the PDF-sourced streams in `observations.toml`. |
| `province_care_scanned.csv` | Per-province isolation occupancy, beds and 24h patient flows read from the occupation tables and the care-continuity prose, one row per (SitRep, province) with the source text quoted. Feeds the `province_isolation_history`, `province_bed_capacity_history` and `province_admissions_history` blocks. |
| `onset_curve_scanned.csv` | Confirmed cases by symptom-onset date, digitised from the analytique-format SitReps' onset epidemic-curve figure (one block per vintage). Fitted as the symptom-onset reporting-triangle stream; see the section below. |
| `health_zones.csv` | One row per health zone in the manifest zone blocks: manifest key, label, province, WorldPop population, polygon centroid and DHIS2 code. Read by `load_health_zones()`. See the health-zone section below. |
| `released_estimates.csv` | Published point estimates for comparison. |
| `onset_dashboard_history.csv` | Confirmed cases by symptom-onset date read from the INRB-UMIE dashboard's onset charts, one block per dashboard build, national and province levels. `onset_dashboard_history_zones.csv.gz` holds the health-zone charts. Not fitted. See below. |
| `report-snapshot*.toml` | Frozen Imperial report point estimates at fixed vintages. |

## Where the data comes from

DRC national figures are the INSP (Institut National de Santé Publique) situation reports for the 17th Ebola epidemic.
Two sources feed the manifest:

- The cumulative confirmed-case, confirmed-death, recovered and isolation series are cross-checked against the INRB-UMIE mirror's `national_*` daily CSVs (<https://github.com/INRB-UMIE/BDBV2026-Data>, `data/insp_sitrep/processed`).
  `scripts/confirm_insp_data.jl` runs that check. It reads the mirror as a second transcription of the same PDFs, never as a replacement for them.
- Every other stream (suspected daily inflow, the 24h analysed laboratory volume, isolation occupancy, bed capacity, recoveries and the CTE/CT/CI patient-movement rows) is read directly from the SitRep PDFs and recorded in `insp_sitrep_scanned.csv`.

INSP is the primary source: it publishes first, and since SitRep 059 (12 July 2026) its richer "analytique / édition quotidienne" PDFs carry content the mirror does not transcribe (epidemic curve by symptom-onset date, age/sex pyramids, five provinces).
The mirror usually lags INSP by a report or two.

## Province isolation occupancy and beds (`province_care_scanned.csv`)

The occupation table (Tableau IV, V, 5, 6 or 7 by vintage, to SitRep 080) and the per-province care-continuity prose from SitRep 081 print, for each province that reports, the patients in isolation at the end of the day, the bed count and often the 24h admissions and discharges.
`province_care_scanned.csv` holds one row per (SitRep, province) with a printed figure, with the source text quoted, produced by `scripts/scan_province_care.jl`.
`province_care_read.csv` is an independent blind read of the same PDFs in the same layout, made without sight of the scan.
A blind reader takes only the `sitrep` and `report_date` columns from `insp_sitrep_scanned.csv`, because its `notes` column already carries per-province occupancy figures for many vintages.
`scripts/province_care_manifest.jl` reconciles the two: a cell enters the manifest when both reads agree, or when only one read carries a figure for that (SitRep, province), and it stops on any disagreement, which has to be settled against the PDF and recorded in the CSV.

To advance the two blocks when new reports land, after `download_sitreps.jl`:

1. `julia --project=scripts scripts/scan_province_care.jl` rescans every PDF and rewrites `province_care_scanned.csv`.
2. Append a blind read of the new reports to `province_care_read.csv`, in the same layout, made by a reader who has not seen the scan, its script or the manifest.
   Read the `Prise en charge holistique` section (1.5 or 2.5 in the analytique format; the `Continuité des soins` heading covers logistics, not counts).
   Written-out numbers count (`onze (11)` is 11), `aucune sortie` is 0 discharges, and a province with no paragraph that day has no row.
3. `julia --project=scripts scripts/province_care_manifest.jl > /tmp/care_blocks.txt` stops on any cell the two reads disagree on; settle it against the PDF and record the decision in the CSV before rerunning.
4. Replace the `[province_isolation_history]`, `[province_bed_capacity_history]` and `[province_admissions_history]` blocks (all their sub-tables) in `observations.toml` with the printed ones, keeping the file LF-terminated with one final newline.
5. Run the province loader tests (`test/test_province_care.jl`) and `pre-commit run --files` on the three files.
A province paragraph that repeats an earlier report's word for word, or says it carries the day before forward, is a stale carry-forward.
List its (SitRep, province) in `STALE` in `scripts/province_care_manifest.jl`, with its reason, so the manifest leaves it out of both blocks; the CSVs keep the printed values.
The list holds Haut-Uélé on SitReps 152, 159, 163, 183, 190, 192 and 200, Bas-Uélé on SitReps 155 and 156, Ituri and Nord-Kivu on SitRep 176, Nord-Ubangi on SitReps 181 and 183, and Sud-Ubangi on SitReps 183, 197, 207, 219 and 220 (see the notes below).
The committed `province_care_scanned.csv` is kept and each new report's scan rows are appended to it, because a full rescan reverts the hand-settled cells listed below.
A single printed figure that cannot be right is listed in `MISPRINTED` by (SitRep, province, CSV column), and only that cell is left out of its block; the list holds SitRep 164 Nord-Kivu admissions, SitRep 177 Ituri patients and Nord-Kivu admissions, SitRep 179 Nord-Kivu patients, SitRep 181 Nord-Kivu admissions, SitRep 192 Ituri patients, SitRep 195 Sud-Ubangi patients and SitRep 197 Haut-Uélé patients.
A province occupancy dated after the last day of the national `isolation_history` is left out of `[province_isolation_history]`, since the province counts are fitted as splits inside the national window, and it enters once a later tile is printed (SitRep 164's four counts entered with SitRep 165's tile).
The script reads that date from `observations.toml`, so advance the national `isolation_history` before step 3.
Table-era bed counts (to SitRep 080) are taken from the scan's `Nombre de lits` row alone, because the blind read's table-era bed figures are implied from the printed rate, which the national `bed_capacity_history` already carries.
The manifest blocks `[province_isolation_history]`, `[province_bed_capacity_history]` and `[province_admissions_history]` carry the occupancy, bed and 24h admissions series as one `[block.province]` sub-table per province with its own `dates` and `values`, because coverage differs by province and by day.
A province that prints nothing on a day has no entry; a printed zero is a zero.
Where a report distinguishes patients in normed structures from the total hospitalised (Nord-Kivu from SitRep 125), the occupancy is the total.
Each bed entry is the province's printed beds, or, when the patients exceed the printed beds, the larger of those and the beds implied by the printed occupancy rate (patients / rate x 100) (`scripts/province_effective_beds.jl`).
The patients held are not a bed count, so a province can hold more patients than beds.
Nord-Kivu prints rates of 119 to 143% from 15 July to 9 September, which give back its printed beds to within a few, and from 16 September patients above a stale bed count, where the rate implies about 390 to 420 beds (511 on 21 September).
The CSVs keep the printed counts, and the two reads' occupancy rates are reconciled like the other cells.
The model scores these as splits of the printed sum of the provinces present each day, alongside the national tile and national implied capacity, which are unchanged.
From SitRep 081 the national `bed_capacity_history` is the sum of the provinces that print a bed count that day.
A day on which a province holding at least 5% of the beds prints none is dropped from the national capacity likelihood, so a silent province is not read as closed beds.
The share is taken against the sum of each province's last printed beds.
A day is kept when the national figure still carries the silent province's beds.
A province silent for more than 14 days is treated as no longer reporting.
The longest gap after which a province printed beds again is 10 days, for Nord-Kivu in August.
Nord-Kivu and Haut-Uélé each hold more than 5% of the beds, and Sud-Kivu, Tshopo and Bas-Uélé each hold at most 2%.

## Symptom-onset epidemic curve (`onset_curve_scanned.csv`)

From SitRep 059 the analytique PDFs carry a figure of confirmed cases by symptom-onset date (`courbe épidémique par date de début des symptômes`, DHIS2 line list), split by outcome (Vivant / Décédé).
It is the only published source for the onset-date distribution, and it is a raster bar chart with no accompanying data table.
`scripts/digitize_onset_curve.jl` (the dependency-free Julia reference) recovers the daily counts from the figure pixels and writes one block per vintage to `onset_curve_scanned.csv` (columns `sitrep`, `report_date`, `onset_date`, `confirmed_alive`, `confirmed_dead`, `confirmed_total`).
A Python port (`scripts/digitize_onset_curve.py`) for the automated data-updater produces a byte-identical file.
The Julia script is the reference and this file is its output, so a disagreement between the two is a fault in the port.
`test/test_onset_digitiser.jl` holds them to that whenever `data/sitrep_pdfs` is present: it re-digitises three figures with the reference and runs the port over the whole set, comparing both against the committed rows.
See `scripts/README.md`.
Both self-calibrate each figure from its axis ticks.
The only manual input is each vintage's rightmost x-axis tick date (in the script `CONFIG`).

These counts are approximate.
Against the printed figure `n` (SitReps 064 to 131; the 059 to 062 figures print none) the digitised total is within 2.1% everywhere and within 0.5% on 44 of the 61 vintages.
The largest gaps are SitRep 126 at −2.1% (5650 against n = 5 771), SitRep 129 at −1.9% (5784 against n = 5 896) and SitRep 118 at −1.3% (5192 against n = 5 263).
Individual daily bars carry pixel rounding of about ±1 case at the small September renders (2.8 px per count) and less before.
The faded bars inside the `données potentiellement incomplètes` band are read like any other.

Late reporting only ever adds cases, so an onset date's count must be non-decreasing across vintages.
On onset dates more than three weeks before the earlier vintage's report date, consecutive distinct snapshots differ by 0.40 cases per day on average (L1) and fall on 14% of such days, almost always by a single case.
A between-vintage increment of one is therefore at the noise floor and anything larger is signal.
See issue #488.

SitReps 061 and 062 reuse one figure, as do 069/070/071 and 073/074 (identical n = 2 567, identical digitised total and day count).
SitReps 079/080 now reuse one too (identical n = 2 915, identical digitised total 2 770 and day count, md5-verified byte-identical embedded images).
The twenty-five scanned vintages therefore hold nineteen distinct onset snapshots (report dates 12, 13, 14, 17, 18, 19, 20, 21, 22, 25, 26, 30, 31 July and 1, 3, 4, 5, 9, 10 August); the 2 August (080) vintage shares its figure with 079 and the 10 August (088) vintage shares its figure with 11 August (089), both duplicates, while 3, 4, 5 and 9 August (081, 082, 083, 087) are all fresh distinct snapshots. SitReps 081-083 also carry a caption/page mislabelling distinct from 080's: their onset-date figure sits on page 5 under the "FIGURE 3 — COURBE EPIDEMIQUE PAR SEMAINE DE NOTIFICATION" caption (a notification-week label), while page 6's own "FIGURE 4 — COURBE EPIDEMIQUE PAR DATE DE DEBUT DES SYMPTOMES" caption has no image beneath it at all. The scripts already locate figures by pixel signature rather than caption text (see the 080 note above), so this does not need a page-fallback fix; what SitRep 081 needed instead was a lower axis-tick pixel-intensity cut (081's JPEG-compressed rendering has tick marks as faint as 1px, below the previous cut floor of 2). SitReps 084-086 carry no onset-date figure at all in the shorter "MVEBDB" brief format introduced at 084 - their "Évolution de cas par date de début des symptômes" section instead plots a *different* chart, a weekly notification-date bar count (own subtitle "Cas confirmés vivants et décédés par semaine de notification", x-axis "Date de début de semaine de notification"), confirmed by rendering and reading the embedded image directly rather than trusting the (identical, onset-labelled) section caption; none of the three are digitised. SitReps 087-089 restore the genuine daily onset-date figure (same subtitle/axis/incomplete-data-band style as 081-083), so all three are digitised: 087 is a fresh distinct snapshot, and 088/089 (10/11 August) share one md5-identical embedded image, extending the reprint pattern already seen at 080 and elsewhere.
SitReps 059 and 060 are not a repeat despite sharing a digitised total of 1821: they differ on three days, so they count as two snapshots.
Reprints are collapsed by exact value equality over the digitised block rather than by a list of vintage ids, so a new reprint is caught without a change to the loader.
Treating a reprint as a fresh snapshot would fabricate an increment of exactly zero and bias the fitted delay towards fast reporting.
SitRep 068 (21 July) is included: its PDF was unreachable while the INSP fetch was broken, and it does carry a figure (n = 2 308).
The embedded figure is re-rendered at whatever size the layout needs and moves in both directions: it shrinks to 1009×583 at SitRep 069 (against 1257×698 for SitRep 064) and then grows to 1277×799 at SitRep 072.
Both moves have broken detection once (the shrink by falling under an absolute blue floor, the growth by pushing anti-aliasing over an absolute orange cut).
This is why the figure-detection and axis-tick thresholds in both scripts are pixel fractions rather than counts.
SitRep 080 broke the page-locator instead of the pixel thresholds.
The chart image sits on page 5 as usual, but its own selectable caption text this vintage misreads `par semaine de notification`.
The matching `date de debut des symptomes` phrase appears only on page 6, with no image of its own there, so a same-page caption lookup landed on the wrong page.
Both scripts fall back to the immediate neighbouring pages when the caption page has no qualifying image.
That widened search pulled in a second blue-heavy image, the provincial case map, which passed the old blue-fraction floor (0.02).
Raising it to 0.055 (measured range: onset charts 0.066–0.125, the map 0.045–0.047 across every vintage checked) separates them with margin on both sides.
Both fixes were verified to reproduce every previously committed block (059–079) unchanged before the SitRep 080 block was accepted.
SitRep 081 broke the x-axis tick detection instead: its JPEG-compressed figure renders the weekly tick marks only 1px tall (max dark-pixel band value 2 in a 7-row window, against the working threshold of 2), so the old `cut in (4,3,2)` loop recovered only ~10 of the 19 ticks, inflating pixels-per-day and undercounting to 1411 against the printed n = 3 066 (−54%), far outside the noise band. The fix runs the cut loop down to 1 and narrows the tick band window from `base+2:base+8` to `base+2:base+6` so a low-cut scan cannot pull in the x-axis date-label text further down, keeping the most complete regular weekly tick row. With it, SitRep 081 recovers the full 19-tick axis (ppd 6.714 vs 080's 6.643) and digitises to 2926 against printed n = 3 066 (−4.6%, back inside the band), and SitRep 082 digitises to 2967 (a fresh figure, reported n read off the axis at digitisation time). Both scripts (`.jl` and the byte-identical `.py`) were verified to reproduce every previously committed block (059–080) unchanged before the 081/082 blocks were accepted.

SitRep 087's figure broke the y-axis count scale instead. Every figure through SitRep 083 draws its y-axis gridlines at 0/20/40/60/80, and both scripts hard-coded that increment as the pixels-per-count divisor. SitRep 087's figure (and 088/089's shared reprint) draws its gridlines at 0/25/50/75 instead - confirmed by reading the printed tick labels directly, since the pixel geometry of an evenly-spaced tick strip cannot itself say whether the spacing means 20 or 25, any more than it can say what date the rightmost tick is (see `last_tick` above). Applying the old /20 divisor to a 25-count grid undercounts every bar by a scale-dependent amount, and this one was caught only because it broke the reporting-triangle invariant on dates that should have been stable: SitRep 083's 15 May onset count reads 26, and the same figure misread through the wrong divisor came out as 8 - a fall of 18 on a date twelve weeks old, far past where late reporting could plausibly still be arriving. The fix adds a per-vintage `Y_AXIS_STEP` override (defaulting to the historical 20, so it changes nothing for 059-083) alongside `CONFIG`, read off each new figure the same way `last_tick` is. With it, 087 digitises to 3233 against printed n = 3362 (-3.8%, inside the established band) and 088/089 to 3049 (-9.3%, outside the -5.0%/+1.6% band measured over 059-083 but explained by the same axis-truncation mechanism at a larger-than-usual scale: 087-089's last tick stays fixed at 5 August - the last date 083's own figure covered - while the report date advances to 9-11 August, so a growing share of the recently-confirmed cohort has an onset date past the plotted axis and is silently excluded from the digitised total while still counted in the printed n; see the axis-gap paragraph below). Both scripts were verified to reproduce every previously committed block (059-083) unchanged before the 087-089 blocks were accepted.

SitReps 090 and 091 reprint 088's figure, and SitRep 093 reprints 092's.
SitRep 094's last tick is 17 August, one day past its own rapportage date and equal to its `date de publication`; SitReps 095 and 096 reprint its figure.
SitReps 068, 082, 094, 101, 108, 115, 122 and 129 all carry that one-day lag, while 102, 116 and 130 print a tick equal to their own rapportage date.
The axis is anchored to a fixed weekly grid, so the last tick holds while the report date advances: 17 August for 094 to 100, 24 August for 101 to 107, 31 August for 108 to 114, 07 September for 115 to 121, 14 September for 122 to 128, 21 September for 129 to 134 and 28 September for 136 to 141.
Every tick was read off the rendered figure, most by two blind readers, and the L1 date-alignment check in `test/test_onset_digitiser.jl` lands on shift 0 for every consecutive pair.
SitRep 098 is not digitised.
Its figure is the only one embedded losslessly (1267x789 against JPEG at about 830x510 for its neighbours) and the colour-mask reader read it 7% high on the same data; the outline reader has not been checked on it, so see issue #594 before adding it back.
SitReps 101 and 102 are distinct images (827x534 and 825x455) with the same 24 August tick.
SitRep 105 reprints 104's figure and SitRep 107 reprints 106's; page 4 of 107 carries a second, changed image, so a reprint is judged on the onset chart's own pixels.
SitRep 108's render (802x479) anti-aliases the baseline and the weekly ticks into the 120 to 180 near-grey range, which is why the reader ranks baseline rows by their longest run under a <180 mask and tries both masks for the tick row.
SitRep 109 reprints 108's figure.
SitRep 131 reprints 130's figure (byte-identical embedded JPEG).
SitRep 134 reprints 133's figure (byte-identical embedded JPEG).
SitRep 110 is not digitised: its page-4 caption still reads "par date de début des symptômes" but the embedded chart is titled and axis-labelled "par date de notification" (n = 5 710), a different basis; see issue #644.
SitReps 111 to 114 resume the onset-date basis.
SitRep 135 is not digitised for the same reason: its page-4 caption is unchanged, but the embedded chart is titled and axis-labelled "par date de notification" (n = 7 368).
SitRep 136 returns to the onset-date basis (n = 6 256, last tick 28 September) on a new 735x502 render.
Its washed fill on the tick columns reads as gridline and dropped two bars, so the reader now reads such a day again without the tick-column skip; 136 reads 6 172 (-1.3%, issue #1018).
SitRep 137 reprints 136's figure (md5-identical embedded JPEG).
SitReps 139, 140 and 141 (n = 6 417, 6 468 and 6 505, last tick 28 September) are digitised on renders of about 730x416 to 731x434, and read 6 408, 6 368 and 6 511 (-0.1%, -1.5% and +0.1%, issue #1061).
These renders split a weekly tick in two or lose ticks altogether, so the tick chain steps over up to two clusters off the weekly grid and accepts a gap of up to three weeks.
Their date labels reach into the tick row, washed bars on tick columns read to a grey band, and the faded bars past the last tick have no outline, each fixed in the reader as `scripts/README.md` describes.
On onset dates to 7 August the three blocks differ from the dashboard's 2 October snapshot by 0.27 to 0.65 cases a day, at most 2 a day except 141's 6 May, which reads 7 against 1 in every other source.
SitRep 143 (n = 6 621, last tick 05 October) is digitised on a 725x424 render and reads 6 609 (-0.2%, issue #1106).
Its washed 14 September bar on a tick column breaks at a grey band below its outlines, so a day between two outline columns of the same height that reads below them, beside a washed column with fill but no outline, is read again without the tick-column skip.
Its faded bars inside the incomplete-data band have no outline before the last tick either, so a day there whose columns disagree reads the level run of columns centred nearest it.
On onset dates more than 56 days before the report the block differs from the dashboard's 2 October snapshot by 0.38 cases a day, at most 5.
SitReps 144 and 145 reprint the 143 figure byte for byte (the same image md5 and n = 6 621).
SitReps 146 and 149 (n = 6 823 and 7 136, last tick 05 October) are digitised on 724x418 and 718x411 renders and read 6 830 and 7 132 (+0.1% and -0.1%).
SitRep 147 (n = 7 054) is not digitised, nor 148, which reprints it byte for byte: inside the incomplete-data band its 6 October reads 11, the edge of the 13 bar before it, where the bar stands at about 4 by eye.
On onset dates more than 56 days before the report, 146 differs from the dashboard's 7 October snapshot by 0.28 cases a day and 149 from its 9 October snapshot by 1.00.
SitReps 151, 153 and 158 are digitised (#1138, #1148).
SitRep 151 (n = 7 284, last tick 12 October, 836x493) reads 7 207 (-1.1%), SitRep 153 (n = 7 388, last tick 12 October, 817x459) reads 7 360 (-0.4%) and SitRep 158 (n = 7 660, last tick 19 October, 828x443) reads 7 651 (-0.1%).
On settled onset dates they differ from the dashboard's 12, 15 and 19 October snapshots by 0.55, 0.34 and 0.33 cases a day.
Reading them needed four reader changes, each with a synthetic test.
- A short bar whose dead segment is dark enough to pass as outline in every column is read as the level run of those columns. Before this, the reader dropped the day or read the bar before it (153's 12 to 14 May, 151's 14 May and 17 July).
- A window column that reads a bounding outline's height, where the first column past that outline reads it too, belongs to the next bar and is dropped. This removes a 4 May bar of 3 to 8 that the dashboard has at 0, in 150 and in the committed 112 and 143 to 145.
- At the last tick, fill with no outline pixel and no outline to its right is the band's pink, not a bar (151's 12 October).
- Under the dashed line, two agreeing soft columns outvote a middle column that reads to the alive/dead junction (158's 14 May).
SitRep 150 (n = 7 262) is not digitised: its 29 July reads 69 against 51 in every other vintage, because the 28 July outline is drawn across two columns and the second reads two pixels off the outline, too far for the rule above.
SitRep 152 reprints SitRep 151's figure byte for byte.
SitRep 154 (n = 7 438) is not digitised: it reads 4 May as 5 and 11 May as 5, against 0 and 2 in the dashboard.
SitRep 155 reprints SitRep 154's figure, SitRep 156 is a new render with SitRep 154's n and last tick, and SitRep 157 reprints SitRep 156's, so none adds an extract.
SitRep 159 is a new 733x392 render with SitRep 158's n and last tick, so it is the same extract and is not digitised.
SitRep 160 (n = 7 709, last tick 19 October, 739x525) reads 7 715 (+0.1%), and on settled onset dates differs from the dashboard's 22 October snapshot by 0.32 cases a day.
Reading it needed two reader changes, each with a synthetic test.
- Outside the incomplete-data band, a window whose kept columns show no dark pixel at all has lost its bar's top outline, so it reads the window's outlined columns when they stand more than two counts taller (160's 25 August, read as 31 against 88 to 89 in every other vintage).
- Nothing left of the y-axis line is a bar (160's 23 March, and a 24 and 28 April bar of 1 in SitReps 106 and 107 that the dashboard has at 0).
SitReps 161 and 162 are new renders (732x391 and 732x510) with SitRep 160's n and last tick, so they are the same extract and are not digitised.
SitRep 164's figure (page 4, 732x391) carries SitRep 160's n = 7 709, so it is the same extract and is not digitised.
Its caption reads `au cours des 21 derniers jours`, as SitRep 163's does, but the chart runs from April.
SitRep 165's figure (731x391) also carries n = 7 709.
SitReps 166 to 169 embed the figure at 351x188, too small to read its `n` or ticks with confidence, so none is digitised.
SitRep 167 reprints SitRep 166's image and SitRep 169 reprints SitRep 168's, md5-identical.
SitReps 170, 171 and 173 to 178 reprint SitRep 166's 351x188 image byte for byte (md5 `de8bdecf`), so none adds an extract.
SitReps 179 to 199 print no symptom-onset figure: SitRep 179's Figure 1 is `Évolution quotidienne de cas et décès confirmés depuis le 15/5 -9/11/26 en RDC`, a daily count of confirmed cases alive and dead with no `n`, which no earlier report in the archive carries, and SitReps 180 to 199 print the same chart to their own report dates.
SitRep 169's caption changes to `Répartition des cas confirmés de MVE par date de début des symptômes et par issue du 20 avril au 30 octobre 2026 (n = X)`, with the placeholder printed as is.
SitRep 138 (n = 6 370) is not digitised: its render loses the outline between the 15 and 16 June bars, so 16 June reads 40 against 28 to 29 in every other vintage and the dashboard.
SitRep 112's render (771x433) needs the near-grey mask for the y-axis ticks as well.
On SitRep 133's render (738x452) the strict mask keeps only the 0 and 50 ticks and takes a title glyph for the top one, so the reader uses the near-grey ticks whenever they give a grid finer by more than 15%.
SitRep 115's figure draws bars past its last tick inside the "données potentiellement incomplètes" band, so the reader drops rows later than the report date plus one day.
SitReps 115, 116 and 130 print an onset date past their own report date; `load_onset_curve` bounds each pair's window by the predecessor's report day, which drops the delay-0 cell 115->116 would otherwise score (issue #662 misattributed the R-hat jump that cell caused to 117 and 118).
SitReps 117 and 118 keep the 07 September tick and plot onsets only to 03 and 04 September, behind their own report dates; the shorter coverage intersection only drops cells.
SitReps 122 to 128 print the same first tick, 06 April, and the same last tick, 14 September.
SitRep 125's tick, printed n and y-grid were read by OCR off the embedded raster rather than a rendered crop.
Issue #654 and the issue opened for SitReps 129 and 130 record stable-region falls the colour-mask reader produced; `output/onset_curve_audit.md` (`task onset-audit`) tabulates what the outline reader gives on the settled bars of every consecutive pair.
Issue #673 tracks SitRep PDFs that insp.cd has at times stopped serving; the reader reuses the committed block of any vintage whose PDF is absent.

Each figure also stops its x axis short of its own report date, by anything from zero to eight days, and the last bar it prints is often a substantial count rather than a tail fading to zero.
An onset date past that axis is a date the figure says nothing about, not a bar of height zero.
Those cells are dropped rather than read as zeros.
The axis gap is about five days for most vintages, close to the reporting delay itself.
Reading it as "nothing reported yet" would force the fitted hazard to near zero over the first five days and pile the missing mass onto the delay at which the axis first covers the date.

The render INSP lays the figure out at moves between vintages (823x501 at SitRep 103, 1118x710 at 104/105, 778x440 at 106/107, about 750 px wide from 111) and the small renders are JPEG-compressed with chroma subsampling, which washes the fill colour out of a 3 to 4 px bar and leaves one saturated column per bar.
The reader therefore does not depend on fill colour for the height: it reads each bar's top as its dark outline, the same in every column, and segments bars by their outline columns.
This removes the per-vintage level shift that fixed colour masks introduce (issue #636), leaving pixel rounding.

This stream is fitted.
`load_onset_curve` (`src/onset_curve.jl`) reads the file, collapses reprints, drops vintages reported after the manifest cut-off and builds the between-vintage increment cells.
`onset_reporting_model` (`src/models/observations.jl`) fits them through a discrete reporting-delay hazard whose asymptote carries ascertainment.
It is the only direct observation of the latent onset series, every other stream seeing it only after a further convolution.
Advancing `as_of_date` in `observations.toml` past a newly digitised vintage's report date picks that vintage up with no code change.

### Rough onset-to-report delay

Because each vintage redraws the same onset cohort at a later report date, the scanned curves form a reporting triangle.
Old onset dates are stable across vintages while recent ones fill in as more confirmations arrive, for example onset 10 July reads 4 → 9 → 27 → 33 → 37 → 39 → 40 across the 12, 14, 17, 18, 19, 20 and 22 July snapshots.
Taking the latest snapshot as the near-complete reference for onset dates at least ~12 days old, the empirical proportion of eventually-reported confirmed cases reported within `d` days of onset is around 55–60% by 7 days, 85% by ~10 days and 90%+ by ~12 days.
By ~2.5 weeks that proportion reaches 95%, near-complete (98–99%) by ~3 weeks, with a median of ~5–6 days.
The 7-day figure is the least well determined of these.
A fuller reanalysis of the same triangle put it at 54–62% with a 95% interval of 43–68%, wide because the digitisation noise is close in size to the between-vintage increments the estimate rests on.
Quote the interval, not the point.
This supersedes the earlier three-snapshot estimate and shifts it slightly later.
The seven-snapshot curve is flatter through the second week than the three-snapshot one suggested.
This is still a coarse estimate: it rests on seven digitised snapshots over a ten-day window, the reference snapshot is itself right-truncated for its most recent onsets, and the delay it measures is onset → confirmed-and-reported (it folds together care-seeking, lab confirmation and reporting).

Two caveats have been added since these figures were computed, and neither has been folded into them.
The 21 and 25 July snapshots now exist (nine distinct snapshots, not seven), so the estimate is one report behind at both ends.
The scan noise documented above is two-sided and of the same order as the between-vintage increments this estimate is built from, so the quoted percentages are almost certainly more precise than the data supports.
Treat them as indicative.
The model carries the noise through.
The fitted reporting-delay hazard in `onset_reporting_model` scores the increments under a heavy-tailed likelihood whose scale is built from the measured digitisation error, and the analysis report quotes the delay with its posterior interval.
Prefer that estimate over the arithmetic above.

## Health-zone confirmed cases and deaths (`zone_confirmed_history`, `zone_death_history`)

From SitRep 018 (1 June 2026) the reports carry a table of cumulative confirmed cases and deaths per health zone within each province (Tableau 2, `Répartition des cas et décès confirmés par province et zone de santé`; the wording and numbering vary by era).
`scripts/scan_zone_tableau2.jl` reads it from every PDF and writes the two blocks (`task zone-tableau2`).
Each block shares one `dates` array and has one dotted `province.zone` array per series, plus a `province.unallocated` array for every province.
Zone keys are the folded ASCII form of the SitRep name (`boma_mangbetu`, `nia_nia`, `makiso_kisangani`, `wanie_rukula`).
A zone absent from a vintage's table has no confirmed case yet and is recorded as 0, the same convention as the province blocks.

The table has been printed in four layouts.
SitReps 018 to 032 head each province with a bare name and close it with a `Sous-total` row, and print the Létalité without a `%` sign before 021.
SitReps 034 to 058 put the province totals on the province row itself.
SitReps 059 to 083 add the 24h columns to the right of the Létalité.
SitReps 088 onward add an `A ventiler` row of deaths in the province's treatment centres not yet attributed to a zone, with `NA` in its cases cell.
SitRep 033 gives the split as prose only, 084 to 086 (the brief format) carry no zone table, and 087 prints the 24h flow with no cumulative columns.
None of those four is scanned.
From SitRep 124 the caption drops `de santé` and carries the date instead, reading `par province et zone du 15 septembre 2026`.
The table itself is unchanged, so the scanner matches the caption as far as `par province et zone`.
The series run to SitRep 228 (28 December), with SitReps 169 (30 October) and 185 (15 November) listed in `[skip_dates]` (see the SitRep 170 and SitReps 185 and 186 notes below); SitReps 142 (3 October) and 172 (2 November) are not published on insp.cd.
From SitRep 147 Dakwa (Bas-Uélé) is carried in the Bas-Uélé unallocated row, because it has no polygon in the health-zone map (see the inclusion rules below).
SitReps 048 (1 July) and 057 (10 July) are in `insp_sitrep_scanned.csv` but have no PDF in the archive, so they are not scanned either; the scanner lists any report in that position.
On 11 November `download_sitreps.jl` did not fetch SitReps 023 and 046 into a fresh archive, and its log does not name them, so a rescan from that archive loses their rows in `province_care_scanned.csv`, which is kept as committed rather than regenerated.
SitRep 048 (1 July) is filled from the INRB-UMIE mirror under the fallback order below, since its zones sum to the national totals; SitRep 057 (10 July) is not, since the mirror's zones sum to 1 878 cases against the national 1 873.
The province blocks carry 1 July from the same mirror zones and 26 July (SitRep 073, whose Tableau 1 contradicts itself) from the committed Tableau 2 zone column.
A paste of the scanner's output drops 1 July, so append new vintages instead.

The unallocated row is the report's own count of cases and deaths it has not attributed to a zone.
It is worded `Autres ZS (données non ventilées)` (018 to 032, 94 cases and 10 deaths throughout), `Autres zones non encore identifiées` (034 to 058, 17 cases), `Non identifiées` (059 to 068, 17 cases) and `A ventiler` (088 onward, deaths only).
It is kept as `<province>.unallocated`, with a printed `NA` recorded as 0, so that the zone rows plus the unallocated row partition the province.
Only Ituri has ever printed one; Bas-Uélé's row from 8 October holds Dakwa, a named zone the map lacks, not a count the report leaves unattributed.
Its count falls three times: on 18 June (SitRep 035) from 94 cases and 10 deaths to 17 and 0, on 22 July (SitRep 069) from 17 cases to 0, and on 30 October (SitRep 169) from 493 deaths to none, the row not printed after the Ituri harmonisation of 29 October (issue #1188).
SitRep 170 (31 October) prints it again with 493 deaths.
Each fall is a reattribution of counts the report had carried as unallocated into named zones, so on those dates the zone rows rise by more than the province (163 zone cases against a province increment of 86 on 18 June, and 374 clamped zone cases against 347 on 22 July).
The composition model leaves those Ituri vintages out: `zone_increment_matrix` zeroes the patch's column on any date its unallocated count falls and lists the dates, and since the increments are differences of cumulative counts the next vintage is unaffected.

A named zone's cumulative count can also fall, which `zone_cumulative_falls` reports when the fall is more than one.
The increment there is clamped to zero, which reads the zone as having no new count that vintage.
Where the table prints the 24h columns (`Situation du jour (24 h)`, from SitRep 060), the zone's own `Nouv. cas` or `Total décès confirmés` figure that day replaces the clamped zero.
These figures are recorded only on the flagged zone-vintages, in the sparse blocks `[zone_confirmed_revision_24h]` and `[zone_death_revision_24h]`, one `[block.province.zone]` sub-table each with its own `dates` and `values`.
They are read with `pdftotext -layout`, and the `source =` string quotes each cell.
A blank 24h cell is recorded as 0, since the province row's 24h figure is the sum of the printed zone cells.
A printed negative (Katwa's `-2*` on 26 July, the harmonisation itself) is recorded as printed and read as no new death.
Every other zone-vintage keeps its cumulative difference, and the vintages the death composition leaves out for a zone fall stay out.
The three falls on 11 June (SitRep 028) have no 24h column and stay clamped.
SitRep 169 restates Ituri's zones in the same harmonisation, so six case falls (Bunia, Kilo, Komanda, Lita, Mambasa, Mongbwalu) and three death falls (Aru, Kilo, Logo) carry their printed 24h figures.
SitRep 174 restates Biena (Nord-Kivu) from 48 cases and 19 deaths to 26 and 9, moving into Beni the 22 SitRep 173 cases that 173's own messages clés place in Beni, so Biena carries its blank 24h cells as 0 for both.
SitRep 186 restates Lubunga (Tshopo) from SitRep 185's 2 deaths, printed `2**` against 1 case and footnoted `**En cours d'harmonisation`, to 0. A named zone's deaths cannot exceed its cases, so 15 November is in `[skip_dates]` for both zone blocks (#1269).

Spelling varies between vintages.
The scanner's alias table resolves `Gethy` to `gety`, `Nai-Nia` (SitRep 030) to `nia_nia`, `MakisoKisangani` (SitRep 064) and the wrapped `Makiso-` / `Kisangani` to `makiso_kisangani`, the wrapped `Boma` / `Mangbetu` to `boma_mangbetu`, `Bambu-mine` to `bambu` and `Mungbwalu` to `mongbwalu`, plus the variants the mirror's `aliases.csv` records from vintages this archive lacks (`Nyakunde`, `Rumba`, `Mongbalu`, `Tchomai`, `Wanierukula`, `Manguripa`).
Hyphen, space and accent differences need no entry.
The scanner prints every zone key per province with the spellings behind it, so a new variant shows up as a second key rather than a silent second series.
Tshopo province has a health zone named Tshopo (from SitRep 091); the scanner reads a province name met again inside its own section as that zone.
SitRep 140 prints the Ituri `A ventiler` cases cell as `AN`, which the scanner reads as `NA`.
SitRep 177's text layer sets some names one space from their cases cell (`Rwampara 1219`), and the scanner splits the count off.

Validation admits a vintage only when, in every province, the zone rows plus the unallocated row sum exactly to the committed `province_confirmed_history` and `province_death_history` value, and the provinces to the national totals.
On the 14 dates the province blocks do not carry (SitReps 018 to 031, before Tableau 1 existed, and SitRep 073, whose Tableau 1 contradicts itself) the check is against the printed province rows and the national totals instead.
Six vintages are left out because their zone rows do not sum to their own printed province row, so the split cannot be trusted:
034 (Ituri 818/187 against a printed 817/186), 055 (Nord-Kivu 155/88 against 158/89), 059 (every province, the report's own footnote saying the zone split is the consolidated distribution of 10 July while the province rows are current), 081 and 083 (Nord-Kivu deaths two and one short) and 089 (Ituri deaths one short).
SitRep 053 is kept: its zone rows match the committed Nord-Kivu value (149/88) while its printed province row (144/81) does not.
SitRep 080 prints the table with the Létalité column displaced one row down and the province row without one, which the parse tolerates; its cases and deaths reconcile.
SitRep 116 prints `1` in Buta's Létalité cell.

`scripts/confirm_zone_data.jl` (`task confirm-zone-data`) cross-checks both blocks against the INRB-UMIE mirror's per-zone `cumulative_confirmed_cases` and `cumulative_confirmed_deaths` CSVs, its `NA` zone read as the unallocated row.
Of the 9541 case cells and 9543 death cells the two transcriptions share, 9501 and 9506 agree.
The mirror does not yet carry 7, 8, 20, 22, 23 and 24 October (SitReps 146, 147, 159, 161, 162 and 163), and like INSP it has no 2 November row.
It carries 3 October, which INSP has not published, and the blocks leave that date out.
Every disagreement was re-read from the PDF and the manifest matches the printed table in each case.
On 3 June the mirror's unallocated row reads 97 cases and 1 death against the printed 94 and 10.
On 4 and 8 June it gives Miti-Murhesa 1 case against the printed 3 (3 in every vintage).
On 11 June its Goma, Kyondo and Masereka deaths are each one above the printed 0, 1 and 0.
On 15 June it gives Rwampara 192 cases against the printed 159.
On 17 July it gives Makiso-Kisangani 2 cases against the printed 3, and swaps the Lubunga and Mangobo deaths (printed 0 and 1).
On 23 July it gives Rimba 7 cases against the printed 8.
On 6 November it gives Yakoma 3 cases against the printed 4 (SitRep 176 prints its 1 new case, and SitRep 177 prints 4 again), which is also why its national total for that date is one below the printed 10 879.
On 24 August it gives Boga 1 death against the printed 2.
On 17 August eight case cells and three death cells are one to five below the printed SitRep 095 values, consistent with the mirror's 17 August row having been filed before the PDF was published (the mirror-only point described under the inclusion rules).
On 30 October 25 case cells and 27 death cells differ, because the mirror carries SitRep 169's Ituri zones on the SitRep 168 basis that SitRep 170 restored, where the manifest keeps the printed harmonised table and lists the date in `[skip_dates]`.
The mirror also carries a malformed date `2026-06-25]`.
The mirror is a cross-check for these blocks, and a source only under the province and health-zone fallbacks below.

On an update run, in this order:

1. Advance `province_confirmed_history` and `province_death_history` first, since the scanner checks the zone rows against the committed province values.
2. Run `task zone-tableau2` and replace everything from `[zone_confirmed_history]` to the end of `data/observations.toml` with the blocks printed after its `===== paste into data/observations.toml =====` line, leaving one final newline.
3. Check the change is append-only: the old dates are a prefix of the new dates and every old series is a prefix of its new series.
4. Have a blind reader transcribe Tableau 2 of each new vintage from the PDFs alone, without the scan output, and compare it cell by cell with the scanner.
5. Run `task confirm-zone-data`, and take a value from the mirror only under the fallback order below.
6. Update the SitRep and date in "The series run to" and the agreement counts above from the `confirm-zone-data` output, and edit the existing news line for the zone blocks rather than adding one.
7. Run the `test/test_health_zones.jl` and `test/test_load_observations.jl` items and read the "Test Summary" line.

If the zone rows match their own printed province row but not the committed province value, the scanner stops.
Fix the province block or the parse, not the zone blocks.
The scanner lists every report it could not read with a reason, and `Tableau 2 is present but its caption did not match` says the wording moved rather than the table going away.
The mirror's `Dates the mirror carries and the manifest does not` line is the second check, since a recent date there and not here means the scan has fallen behind whatever the reason says.
That is how the 124 caption change was found: the reports had been read as carrying no zone table for five vintages while the mirror carried four of them.
A zone new to the table needs `task health-zones` re-run against a fresh `build/drc_health_zones.geojson`, or its key matches no row in `health_zones.csv`.

`health_zones.csv` and `src/assets/health_zones.geojson` are written by `scripts/build_health_zones.py` (`task health-zones`) from the INRB-UMIE build of the DRC health-zone map (`build/drc_health_zones.geojson`, as served on 5 October 2026, whose geometry is unchanged from the build of 21 September, commit `f489a92`).
That build joins the Ministry of Health `DRC_Health_zones` shapefile from the Humanitarian Data Exchange (<https://data.humdata.org/dataset/drc-health-data>) with WorldPop population counts aggregated per zone (WorldPop 2025, University of Southampton, <https://www.worldpop.org>, CC BY 4.0).
The 69 zone keys in the blocks must each match a shapefile `nom`; two need an explicit alias (`lubunga` to `Lubunga (Tshopo)`, `wanie_rukula` to `Wanierukula`).
Population is the WorldPop count rounded to a whole person and the centroid is the area-weighted centroid of the zone's largest ring.
The centroid is what the zone model's distance kernel and its gravity pull read; nothing else in the model uses the geometry.
The GeoJSON keeps the eight affected provinces' 178 zones with coordinates rounded to four decimals and rings simplified independently by Douglas-Peucker at 0.005 degrees (less for a small ring, capped at 5% of the square root of its area), so a shared boundary can show a hairline gap; its properties are `zone` (the manifest key, empty for a zone with no confirmed case), `label`, `province` and `zscode`.
Wapinda (Nord-Ubangi) is in the blocks at zero before its first confirmed case in SitRep 155, so its patch has a zone (issue #1147).
Yakoma (Nord-Ubangi) enters Tableau 2 at SitRep 167 (28 October) with 3 cases and no 24h count, and is 0 before that.
Kibirizi (Nord-Kivu) enters at SitRep 192 (22 November) with 1 case and 1 death, and is 0 before that; its row in `health_zones.csv` comes from the INRB-UMIE map as served on 24 November, which leaves every other zone's row unchanged.
Kamango (Nord-Kivu) enters at SitRep 228 (28 December) with 1 case and 1 death, and is 0 before that; its row in `health_zones.csv` comes from the INRB-UMIE map as served on 31 December, which leaves every other zone's row and geometry unchanged.
Watsa (Haut-Uélé) enters at SitRep 181 (11 November) with 2 cases and 2 deaths, and is 0 before that; its row in `health_zones.csv` comes from the INRB-UMIE map as served on 16 November, which leaves every other zone's row and geometry unchanged.
Reuse of both files carries the shapefile's and WorldPop's attribution; the INRB-UMIE repository asks that its own epidemiological data be cited through its README, which these files do not use.

### Fetching a SitRep from INSP directly

INSP blocks some default user agents with HTTP 403, but a browser User-Agent returns HTTP 200.
Each SitRep post embeds the real PDF URL in a `pdfemb-data` base64 blob.
To get the direct PDF for a post (find the post at <https://insp.cd/ebola-17eme-epidemie/> or via `check_new_sitreps.jl`):

```sh
UA='Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) AppleWebKit/605.1.15'
# 1. list posts and pick the id/slug you want
curl -s -A "$UA" \
  'https://insp.cd/wp-json/wp/v2/posts?search=sitrep&per_page=100&_fields=id,slug,date'
# 2. decode the embedded PDF URL for that post id, then download it
curl -s -A "$UA" 'https://insp.cd/wp-json/wp/v2/posts/<POST_ID>' \
  | python3 -c 'import sys,json,re,base64; \
c=json.load(sys.stdin)["content"]["rendered"]; \
b=re.search(r"pdfemb-data=([A-Za-z0-9_-]+)",c).group(1); b+="="*(-len(b)%4); \
print(json.loads(base64.urlsafe_b64decode(b))["url"])'
```

`scripts/download_sitreps.jl` bulk-fetches the whole MVE SitRep series from the `wp/v2/media` API instead, so the per-post decode above is only needed for a report the bulk fetch misses (a corrected `_v2` re-issue).

## Dashboard symptom-onset curves (`onset_dashboard_history.csv`)

The INRB-UMIE epidemic dashboard (<https://inrb-umie.github.io/BDBV2026-Epidemic_Dashboard/trends.html>) draws confirmed cases by symptom-onset date for the country, each province and each health zone.
Each chart is stacked into cases with an observed onset date and cases whose onset date was imputed.
Builds up to 24 September inline each chart as an SVG with exact bar heights.
Builds from 25 September draw the charts in the browser from daily counts embedded in the page, which are read directly.
The basis is the INSP/INRB laboratory line list, not the DHIS2 line list behind the SitRep figure, and there is no alive/dead split.
The two sources differ: on 23 September the dashboard has 6018 observed plus 1175 imputed cases where the SitRep 130 figure prints n = 5 944.
The dashboard's observed total tracks the printed figure n to within about 5% in every vintage.
Against the scanned SitRep curve the observed series agrees in every vintage (Pearson r 0.96 to 0.998 on common onset days, mean absolute difference 0.6 to 3.7 cases a day).

The page is rebuilt by CI and committed to <https://github.com/INRB-UMIE/BDBV2026-Epidemic_Dashboard>, so the git history of `trends.html` is the vintage archive.
`scripts/extract_dashboard_onsets.py` reads every commit of that page, reads the SVG bars back through each chart's own axis labels or takes the embedded counts, and keeps one snapshot per distinct data version.
The history holds 55 distinct snapshots from 2026-07-29 to 2026-11-17 out of 208 page builds.
On the 23 September data, built both ways, the two readings agree on every row (issue #1062).
The snapshot cadence is irregular, 1 to 8 days between builds, so a SitRep block is compared with the nearest snapshot within two days of its report date (`task onset-cross-check`).
At the reporting edge the dashboard's line list lagged the SitRep extract by up to 5 cases per day in early August and led it in September.
Columns are `snapshot_date` (the processed-data date in the chart file paths, or the payload's `trends.asof` from 25 September), `commit_date`, `commit_sha`, `level` (`national`, `province` or `zone`), `unit`, `onset_date`, `observed` and `imputed`.
Health-zone rows are in `onset_dashboard_history_zones.csv.gz` with the same columns.
Days inside a chart's range with no cases are written as zero rows.
Provinces and zones each sum to the national chart in every snapshot, except that the 26 and 27 August builds carry a `Kasai` and a `Kasaï` province chart with the same two cases.

To refresh, clone the dashboard repository without blobs and rerun the script.

```sh
git clone --filter=blob:none --no-checkout https://github.com/INRB-UMIE/BDBV2026-Epidemic_Dashboard.git /tmp/dashboard
uv run scripts/extract_dashboard_onsets.py --repo /tmp/dashboard
```

Git fetches each missing `trends.html` blob on demand.
One `git fetch origin <blob sha> ...` with every blob listed by `git ls-tree <commit> trends.html` gets them in a single request.

## Checking for new SitReps (do this before every refresh)

```sh
julia --project=scripts scripts/check_new_sitreps.jl
```

It lists the INSP-published SitReps, compares them with the latest report in `insp_sitrep_scanned.csv`, and prints the gap (exit code 1 if behind, 0 if current).
This is the guard against the manifest silently drifting weeks behind again.

`scripts/download_sitreps.jl`'s bulk fetch had a matching bug, fixed alongside this update: its `sitrep_number` regex required an `N`/`N°`/`No` character before the report digits (the pre-084 filename convention), but every file from SitRep 084 onward is named `SitRep_MVEBDB_NNN_...` with no such character, so the regex matched nothing for 084 onward - not even landing the file in the printed "rejected" list, since `sitrep_number` returning `nothing` skips it before the MVE-vs-other-disease check runs. A report published under this convention was therefore invisible to the bulk walk, silently, with no signal in the script's own output that anything was missed. The fix adds an `mvebdb[_-]*` alternative to the same regex; verified against every filename convention seen in the archive (both old- and new-style) before being relied on for this update, and it does not change which files match under the old convention. If a bulk fetch inexplicably stops advancing again, check `sitrep_number` against the actual filenames on `wp/v2/media` before assuming the archive itself has gone quiet.

## What to read from each SitRep

Read these from the PDF (the `date de rapportage`, not the filename or the publication date, is the key each row is stored under) and record them in the matching `observations.toml` history.
Advance every stream in the table below on each update, whenever the SitRep prints the value, not just the confirmed/suspected headlines.
The isolation, bed-capacity, recovered, laboratory and CTE patient-movement streams move together with the headlines: the treatment/occupancy streams share one Tableau, and the loader invariants tie the latest treatment-flow day to the isolation window.
Advancing the headlines while leaving these behind both drops data and can break the loader test.

| From the SitRep | `observations.toml` stream |
|---|---|
| Headline `Cumul cas confirmés` | `confirmed_case_history` |
| Headline `Cumul décès confirmés` (+ lethality %) | `confirmed_death_history` |
| Headline `Guéris — cumul` | `recovered_history` |
| Headline `Patients en isolement` (+ occupancy %) | `isolation_history`; occupancy → `bed_capacity_history` (= occupancy ÷ rate) |
| Headline / Tableau 3 `Cas suspects du jour`; from SitRep 084 the alert table's `Alertes vérifiées et validées (cas suspect)` Vivants + Décédés | `suspected_daily_history` |
| Laboratory 24h `échantillons analysés` per province (§4.3 table, or §3.2 bullets in the analytique format) | `tests_analysed_daily_history` |
| Per-province patients in isolation, beds and 24h admissions: the occupation table's province rows to SitRep 080, then the `Prise en charge holistique` prose (one paragraph per province) | `province_isolation_history`, `province_bed_capacity_history`, `province_admissions_history`, through `scripts/scan_province_care.jl`, a blind read and `scripts/province_care_manifest.jl` (see the section above) |
| Occupation table (Tableau 6/7, or Tableau 5/6 in the analytique format): `Total admissions (24h)`, `Sorties — décédés / non-cas / évadés`, `Patients au lit (J-1)`, `dont confirmés / suspects` | `treatment_admissions_history`, `treatment_deaths_history`, `treatment_ruleout_history`, `treatment_absconded_history`, `treatment_aulit_history`, `treatment_confirmed_incare_history`, `treatment_suspect_incare_history` |

Always cross-check the confirmed/death/recovered/isolation headline against the INRB-UMIE `national_*` CSV for the same date.
Note any disagreement in the `source =` string and prefer the auditable value.

## Province and health-zone fallbacks

A province or health-zone confirmed-case or death value comes from the first of these that carries it for the reporting date.

1. The INSP SitRep PDF.
2. The INRB-UMIE mirror's per-zone `cumulative_confirmed_cases` and `cumulative_confirmed_deaths` CSVs for the same reporting date.
   A province value is the sum of its zones, which is exact only when the mirror's `NA` row is zero.
   For health zones the mirror must be used when INSP does not publish the zone table.
3. The INRB-UMIE dashboard, only for what it publishes (confirmed cases by symptom-onset date), and only its observed layer.
   Its imputed onsets are biased and never used.
   Its line list lags or leads the SitRep at the reporting edge, so compare it with the nearest SitRep block first.

If none of them carries the value, leave the date out.
Never interpolate.

The mirror needs care.
It has filed a row under its publication date rather than its reporting date, filed a row before the PDF with values one to five below the printed ones, and carried plain transcription errors (#624 and the zone cross-check above).
Check a mirror row against the neighbouring vintages, and hold mirror zone cells to the same sum validation as scanned ones.

A fallback value is marked in its stream's `source =` string with the source and the dates it supplies, as for the 17 August mirror-only point under the inclusion rules.
No row is added to `insp_sitrep_scanned.csv`, since no PDF was read.
When INSP publishes the PDF for that date, re-read the value from it and upgrade the `source =` string, as for SitRep 095.
No script tracks mirror-sourced values, so this check is manual.
`scripts/scan_zone_tableau2.jl` writes only the dates it scanned from PDFs, so pasting its output drops any mirror-only zone date that has no PDF yet.

## Inclusion rules and conventions

- **Cut-off 28 May 2026 (SitRep 014)**: the last vintage with a coherent national laboratory total.
  The suspected cumulative streams freeze at their last stable vintage (26 May).
  Confirmed cases/deaths and the post-cut-off daily streams are recorded and, for the streams the model reads (e.g. the 24h analysed denominators), fitted beyond the cut-off.
- **24h analysed denominator**: only include a day whose confirmed-case increment does not exceed that day's national `analysed` count (you cannot confirm more specimens than you analysed).
  A province that reports "reçus / en cours d'analyse" but no completed count contributes 0, like a non-reporting province.
  Sum only completed per-province analysed counts.
  A province worded "documentés dans le réseau de collecte" rather than "analysés" is a shade looser but usable (precedent: SitRep 065, 18 July, Ituri 167 + Nord-Kivu 127 = 294).
  Note the wording in the `source =` string.
- **Occupation table (Tableau 6/7)**: use it only when it balance-closes (`Patients au lit (J-1) + Total admissions (24h) − Total sorties (24h) = Patients en isolement (Fin J)`) and the `dont confirmés + dont suspects` split sums to the Fin J total.
  Bed capacity = Fin J ÷ `taux d'occupation`, which should equal the printed `Nombre de lits`.
  A carried-forward tile (page-1 isolement count and occupancy rate byte-identical to the prior day with no fresh Tableau to corroborate) is a reporting gap: record the raw value in the CSV note but exclude it from the fitted series (precedent: 30 June, 3–4 July).
  A carried-forward Ensemble column is a narrower variant: the per-province rows and the `Total sorties (24h)` row are fresh and balance-close.
  However, the table's own printed `Ensemble`/Global cell for one row block (typically the Sorties breakdown: Décédés/Non-cas/Guéris/Évadés/Transférés) is a byte-identical copy of the previous vintage's Ensemble cell rather than that day's own row sum.
  Detect it by summing the per-province cells yourself and comparing to the printed Ensemble cell and to the previous vintage's Ensemble cell for the same row.
  If it matches the prior vintage rather than this vintage's own row sum, use the auditable row sum (it will also match the prose paragraph and the `Total sorties` row) and record the printed Ensemble cell as the discrepancy.
  Precedent: SitRep 079, 1 August — Ensemble cells 18/71/15/2/0 were a byte-identical copy of SitRep 078's own Ensemble cells, while the row sums 25/86/42/4/1 matched the prose and `Total sorties (24h)` = 158 exactly.
- **Unpublished reports**: some SitRep numbers were never issued (029/12 Jun, 043/26 Jun, 045/28 Jun).
  The series step over the missing date.
  Note it in the `source =` string.
- **Headline vs table disagreement**: prefer the auditable table sum and record the headline as the discrepancy.
  Precedents: SitRep 009's 220 over the erroneous 119, and SitRep 061's Fin J 736 over the page-1 typo 737.
- **Retrospective harmonisation steps**: when a vintage's asterisked headline jumps far beyond its own 24h new-case count because a provincial base was integrated, record the harmonised headline (it is what the INRB-UMIE `national_*` CSV carries) and state the gross-vs-net split in the `source =` string.
  This makes the artefact visible to whoever reads the increment the daily likelihood fits.
  State the split for both confirmed streams, since a break day applies to cases and deaths alike.
  Precedents: SitRep 065 (18 July, Haut-Uélé/Nia-Nia reattachment, +83 gross vs +77 net cases and +40 gross vs +37 net deaths — both downward, which is what a transfer between provinces looks like rather than a base integration) and SitRep 069 (22 July, Ituri/Nord-Kivu base integration, +97 gross vs +369 net cases and +62 gross vs +236 net deaths — much the largest so far, and called out in the report's own footnote).
- **Skipped vintages (`[skip_dates]`)**: a block keyed by history block name lists vintages the loader leaves out while the manifest keeps them as printed, so the window before each merges into the next.
  It is for a report whose cumulative a later report withdraws, which would otherwise read as a step up and then a fall that the increment likelihood cannot score.
  A zone revision block follows its zone block's list, and a listed date that matches no vintage stops the loader.
  List the same date for `zone_confirmed_history` and `zone_death_history`, since the zone blocks share their vintages.
- **Format change from SitRep 059**: the analytique format moved the 24h analysed counts to §3.2 Laboratoire bullets, dropped the page-1 suspect-death-of-day subtitle, and reports the daily suspect total in Tableau 3.
  The DHIS2 suspect-death-of-day measure is not continuous in this format, so `suspected_daily_deaths_history` is frozen at 11 July.
  See its `source =` string.
- **Tableau 6 (occupation/patient-movement table) drops from SitRep 081**: checked directly against 077-080 (all present, 3 `TABLEAU 6` hits each) vs 081-085 (0 hits, all absent).
  081-083 replace it with per-province prose under a "PRISE EN CHARGE HOLISTIQUE (PECH)" pillar heading (isolement, lits, occupancy% per province, admissions/sorties incompletely); 084-085 drop that too.
  `treatment_admissions_history`, `treatment_deaths_history`, `treatment_ruleout_history`, `treatment_absconded_history`, `treatment_aulit_history`, `treatment_confirmed_incare_history` and `treatment_suspect_incare_history` are frozen at SitRep 080, since no vintage from 081 prints the table that carried them (issue #562).
  `bed_capacity_history` is not frozen — it continues from the PECH/section-1.6 prose's per-province `lits` mentions (a partial, not national, total: whichever provinces print a bed count that vintage), following the precedent already set for SitReps 081-082.
- **SitRep 084 "MVEBDB" brief format**: from 06 August 2026 INSP switched to a much shorter (~6-page) template under a new "TASK FORCE PRESIDENTIELLE EBOLA 17" letterhead.
  It drops the page-1 `Cas suspects du jour` tile, replacing it with the national alert-validation table.
  That table is the pre-084 Tableau 3 transposed, so `suspected_daily_history` continues on its `Alertes vérifiées et validées (cas suspect)` Vivants + Décédés total, which the old table printed as its own `Total cas suspects du jour` row (exact on all 20 overlap vintages; see the block's `source =` string and issue #708).
  SitRep 084 itself is excluded: its Nord-Kivu row both validates and invalidates more alerts than the province received, carrying the national total to 948 (83.1% of alerts validated, against 16.9-33.6% elsewhere in this format).
  It does give the 24h analysed-sample national total directly in prose (§1.4), a cleaner source than the previous per-province summation, so `tests_analysed_daily_history` is unaffected and continues through 085.
  SitRep 085's page-1 isolation tile (595) exactly matches Ituri's own province-level occupancy that day, suggesting it is not a national total (084's equivalent tile was); excluded from `isolation_history`, which steps from 084 straight to 086.
  Full writeup and evidence in issue #562.
  SitReps 086-089 each pass the same cross-check (their national tile exceeds Ituri's own same-day occupancy by a plausible non-Ituri remainder; 089's 570 = Ituri 375 + Nord-Kivu 176 + Sud-Kivu/Tshopo 19 to the exact unit), so all four are back in `isolation_history` — 085 remains the sole excluded vintage in this format so far.
- **Per-zone-de-santé table returns from SitRep 087**: 086 still gives only the page-1 province-summary table introduced at 084; from 087 a new "Cas et décès confirmés par province et zone de santé" table appears (087 gives 24h flow only; 088 onward adds cumulative cas/décès per province too), letting `confirmed_death_history` reconcile against a per-province cumulative sum again from 088 (087's table has no cumulative-deaths column, so that one date rests on the page-1 headline alone).
  The unexplained `**` marker on the page-1 `CUMUL DES DÉCÈS CONFIRMÉS` tile (present with no footnote text at 084-086, see above) is absent from 087 onward — a presentation change with no data effect, since the marker never resolved to footnote text in the first place.
  SitRep 088's §1.4 Laboratoire prose states "78 nouveaux cas" where the per-ZS table and headline both give 68 (53 Ituri + 15 Nord-Kivu); the 78 figure equals Ituri's full 63 `résultats positifs` (53 new + 10 `reprélèvements` of already-confirmed patients) plus Nord-Kivu's 15, i.e. the prose sentence appears to conflate reprélèvements with new confirmations.
  The auditable 68 is what is reflected in the cumulative step; 78 is recorded as a discrepancy in `data/insp_sitrep_scanned.csv` and used nowhere.
- **SitReps 081-083's onset-curve figure is mislabelled, not missing**: the "date de début des symptômes" chart sits on page 5 under the "FIGURE 3 — COURBE EPIDEMIQUE PAR SEMAINE DE NOTIFICATION" caption (a stale/wrong label — the chart's own embedded title and axis both read "par date de début des symptômes"), while page 6's own "FIGURE 4" caption for that exact title has no image beneath it.
  This is the same class of caption/image mismatch as SitRep 080 (see the onset-curve section above), just a different swap.
  084-086 (the brief format) carry a different chart — a bar count whose own caption says "date de début des symptômes" but whose own subtitle and x-axis read "par semaine de notification" / "date de début de semaine de notification" — not digitised; see the onset-curve section and issue #562.
  SitReps 087-089 restore the genuine daily onset-date figure (verified by rendering and reading the embedded image, not just the caption) and are digitised; see the onset-curve section above, including the y-axis-grid digitiser fix that vintage required.
- **Full-length format restored from SitRep 090 (12 August)**: after five vintages (084-089, ~13 July) in the terse 6-page MVEBDB brief, sections 1.1-1.8 return in full (9-10 pages), including per-province Continuité-des-soins prose (admissions/sorties/gueris/deces/occupation/lits, richer than 081-083's Ituri-mostly PECH prose and a partial substitute for the Tableau-6 flow table dropped at 081 - see issue #562, commented on this run with the new prose as evidence for the maintainer to weigh, but `treatment_*` streams are not unfrozen here, that being a modelling decision). Laboratoire and PCI/EDS sections return too, though only Ituri consistently gives a per-sample analysed count (see `tests_analysed_daily_history`'s source string for the per-vintage province coverage, which is patchier than the pre-084 analytique era). Section numbering shifts again at SitRep 093 (15 August, Laboratoire 1.4->1.3, PCI/EDS 1.5->1.4, Continuité 1.6->1.5) with no section dropped, only renumbered - checked directly against 090-092. SitRep 094 (16 August) reverts to the 090-092 numbering (Laboratoire 1.4, Continuité 1.6) and 095-098 keep it, but SitReps 099 and 100 (21/22 August) return to 1.3/1.5. The shift is therefore an alternation, not the one-vintage anomaly recorded here before 099 - checked directly via `pdftotext` across 090-100: 090-092 and 094-098 print 1.4/1.6, while 093, 099 and 100 print 1.3/1.5. No section is dropped in either form, only renumbered.
- **New province: Bas-Uélé, first confirmed case SitRep 090 (12 August)**: 1 case in ZS Buta (a man in his twenties, DDS ~1 August), the sixth province affected. No isolation, occupancy or lab-analysed figures are printed for Bas-Uélé in any of 090-093, so it contributes 0 to every per-province-summed stream, consistent with the non-reporting-province convention already in place.
- **Mixed-direction harmonisation, SitRep 090 (12 August)**: Haut-Uélé's province-table cell carries a harmonisation asterisk with no gross-vs-net split in prose (unlike the 065/069 precedents). Zone-level reconciliation against 089's own per-ZS breakdown localises it to two zones moving in opposite directions: Wamba's case count fell 43->41 (-2, transfer-like) while Pawa's death count rose 11->14 (+3, integration-like) with no matching new cases. National net deltas: +98 cases against a printed 24h gross of 100 (-2 deficit), +56 deaths against a printed gross of 53 (+3 excess) - both explained exactly by the two zones. This does not fit the existing single-direction diagnostic (base integration adds to both streams, transfer subtracts from both), so it is not added to `confirmed_break_dates`; see the SitRep 090 break-date bullet below for why the size of the gap, not its direction, settles that.
- **Retrospective 1-case backfill, SitRep 093 (15 August)**: prose states "Un cas de Makiso (Tshopo), enregistré le 14 août, avait été oublié dans le cumul du SitRep 092." Tshopo's cumulative steps +2 (11->13) against a printed 24h count of 1, exactly reconciling as 1 fresh case + 1 backfilled case. Recorded as a PR note (self-explained, single-province, small), not a `confirmed_break_dates` entry.
- **Mirror-only extension when insp.cd falls behind its own SitRep cadence, 17 August 2026**: insp.cd published no SitRep beyond 093 (report date 15 August) for five days, checked directly against both the `wp/v2/posts` and `wp/v2/media` endpoints (no post or PDF matching a later SitRep exists; the site's only newer post in that window is an unrelated weekly infodemic/rumour-tracking bulletin). Rather than treat the silence as ambiguous, the INRB-UMIE mirror's `national_cumulative_confirmed_cases`/`_deaths` CSVs were checked directly and carried a 17 August point (5105 cases, 2420 deaths; no 16 August row) that insp.cd itself had not yet published anywhere. Because the mirror's own README states its epidemiological data is "manually transcribed from the sitreps" by INRB/INSP staff, this reads as the mirror's internal pipeline running ahead of the public PDF release, not as the outbreak response having paused. Recorded as a single mirror-only point in `confirmed_case_history`/`confirmed_death_history` (the only two streams the mirror carries), with the mirror-only provenance stated explicitly in each stream's `source =` string, distinct from the ordinary PDF-vs-mirror cross-check the rest of the series uses. No row was added to `data/insp_sitrep_scanned.csv` since no PDF exists. This is a narrower version of the section-2 "insp.cd unreachable, proceed from the mirror" rule: here insp.cd *is* reachable and confirms nothing new, so the mirror lead was surfaced (see `scripts/check_new_sitreps.jl`'s mirror-lead check) and acted on only after a human explicitly reviewed and directed it, not automatically. See issue #577.
- **Mirror-only point PDF-confirmed, SitRep 095 (17 August)**: insp.cd resumed publishing on 21 August with SitReps 094-096, closing the gap above. SitRep 095's own province table gives 5105 confirmed cases / 2420 confirmed deaths for 17 August, matching the mirror-only point recorded above to the unit; that point's provenance is upgraded from mirror-only to PDF-confirmed in `confirmed_case_history`/`confirmed_death_history`'s `source =` strings, and issue #577 can be treated as resolved.
- **New health zone, SitRep 096 (18 August)**: Viadana (Bas-Uélé), the province's second confirmed case - checked directly against 090-095, zero hits, a genuine first appearance, not a naming variant of an existing zone.
- **Haut-Uélé bed-capacity step, SitRep 096 (18 August)**: provincial capacity rises from 78 to 130 lits (+52), explicitly explained in prose ("des HGR de Wamba et d'Isiro ont été affectés aux CTE et un pavillon de l'HGR de Wamba aménagé") rather than an unexplained jump.
- **Two retrospective +1-case corrections, SitReps 097 and 100 (19/22 August)**: both are printed, single-province, +1 on cases only, and leave deaths reconciling exactly against the printed 24h gross.
  097 carries a true asterisk on its Tshopo province row ("*Harmonisation des données avec la province de la Tshopo, ramenant le cumul des cas confirmés de 14 à 15 (+1 cas rétrospectif)."), giving national cases net +82 against a printed gross of 81 while deaths net +40 = gross 40.
  100 carries a guillemet-quoted note beneath its province table ("« Un cas confirmé supplémentaire a été intégré au cumul du Haut-Uélé à la suite d'une correction/réconciliation des données, portant le cumul national à 5 514 cas. Ce cas n'est pas comptabilisé parmi les 55 nouvelles confirmations du 22 août. »"), giving cases net +56 against a printed gross of 55 while deaths net +36 = gross 36.
  Because each moves one province by one case, is explained in the report's own printed text, and does not touch deaths, both follow the SitRep 093 backfill precedent (harmonised headline recorded, PR note) rather than the 065/069 base-integration precedent; neither is added to `confirmed_break_dates`; issue #593 records the repeat (referencing #484) for a maintainer decision.
  The phrase "Harmonisation des données" was grepped across the whole local PDF archive and appears only in SitReps 001, 004, 012, 016, 065, 069 and 097.
- **New health zone, SitRep 099 (21 August)**: Mutwanga (Nord-Kivu), stepping the national count 56/151 → 57/151 and Nord-Kivu 12/34 → 13/34 - checked directly against 090-098, zero hits, a genuine first appearance rather than a naming variant.
- **First Bas-Uélé bed count, SitRep 098 (20 August)**: 1 patient for 3 lits at the centre de transit de Limba (ZS de Viadana), the province's first occupancy/capacity line since its first case at 090. SitRep 098 simultaneously prints NO Haut-Uélé paragraph in its Continuité section (checked directly: Haut-Uélé appears only in the 1.6.2 Défis text), a genuine non-reporting gap and not a zero, which is why the partial `bed_capacity_history` total dips to 1186 that day before returning to 1315.
- **Nord-Kivu admissions, SitReps 081, 082 and 083 (3, 4 and 5 August)**: the prose prints "4 admissions de confirmés et 18 de suspects", "11 admissions de confirmés et 43 de suspects" and "8 admissions de cas confirmés et 48 de suspects"; the scan took the confirmed count alone. The totals 22, 54 and 56, which the blind read carries, are recorded in `province_care_scanned.csv` in place of 4, 11 and 8; a rescan reverts them.
- **Province care cells settled against the PDF, SitReps 187 and 188 (17 and 18 November)**: SitRep 187's paragraphs open `La structure enregistre actuellement` or `La province enregistre actuellement`, which the scan does not parse, so it carries only Sud-Ubangi and Bas-Uele on that report (`structure enregistre actuellement` appears in no report from 150 to 186; the section's 2.4 numbering is not new, having alternated with 2.5 since SitRep 157).
  Three of its cells were wrong and are recorded in `province_care_scanned.csv` as the PDF prints them: SitRep 187 Bas-Uele admissions 20, where the scan took the page number 9 at the page break inside `20 / nouvelles admissions`; SitRep 188 Nord-Kivu 359 patients in normed structures and 434 beds (`359 lits occupes sur 434`), where the scan took 359 as the beds; and SitRep 188 Haut-Uele, whose one-line paragraph (`2 nouveaux patients sortis gueris au CTE d'Isiro`) the scan ran into the Bas-Uele paragraph that follows without a colon, taking Bas-Uele's 13 admissions and 13 discharges.
  A rescan reverts them.
- **Province care cells settled against the PDF, SitReps 189 and 190 (19 and 20 November)**: three scan cells are recorded in `province_care_scanned.csv` as the PDF prints them.
  SitRep 189 Nord-Kivu has 361 patients in normed structures and 434 beds (`361 lits occupes sur 434`), where the scan took 361 as the beds, as on SitRep 188.
  SitRep 190 Ituri prints `Taux d'occupation des lits : 23 % pour les confirmes et 46 % pour les suspects` and no global rate, so the scan's 23 is left empty.
  SitRep 190 Nord-Ubangi prints `1 guerison sortie` and `13 sorties de non-cas` and no total, so the scan's 13 discharges is left empty.
  SitRep 190 Tshopo prints `12,5 % (5/40 lits pour les confirmes)`, `(2/22 lits)` for suspects and `(5/32 lits)` at the CTE Meteo; the two blind readers split on its beds (40 against none), so no bed count is recorded.
  SitRep 190's Haut-Uele paragraph repeats SitRep 189's 35 confirmes and 19 suspects, 17 admissions, 2 deaths, 231 cumulative recoveries, 25, 22 and 27 % rates and meal counts, with only its total changed to 71, which its own 35 + 19 does not give, so it is in `STALE`.
  `83 PPL` and the 231 cumulative recoveries appear in no report from 175 to 188 (searched with `pdftotext`), so the repeat is between 189 and 190 alone.
  A rescan reverts the three cells.
- **SitReps 191 to 194 (21 to 24 November)**: cases and deaths rise by exactly the printed counts on all four (+59 and +35, +65 and +22, +69 and +35, +66 and +37), with no harmonisation note (searched SitReps 185 to 194 for `harmonis`, which appears in SitRep 185 only).
  SitRep 192 prints `Une nouvelle zone de santé (Kibirizi, Nord-Kivu)` and adds it to Tableau 2 with 1 case and 1 death.
  Searched every cached report for `Kibirizi`: it appears before only in SitRep 186's PSEA prose (`partenaires à Beni et Kibirizi`), never in a case table.
  The two blind readers and the zone scanner agree on every Tableau 2 cell of the three reports.
  The scanner prints Dakwa (Bas-Uélé) as its own series and leaves the unallocated row at 0, so the three vintages were appended to the committed blocks by hand, with Dakwa kept in `bas_uele.unallocated`.
  `scripts/scan_province_lab.jl` leaves SitReps 191 and 192 out (the Tshopo and Bas-Uélé bullets print no positive count) and misreads 193's Haut-Uélé and Sud-Ubangi bullets, so their laboratory rows were appended from the two blind reads, which sum to 719, 452 and 507.
  `scripts/scan_province_care.jl` returns no row for SitRep 192 and misses most cells on 191 and 193, so the two blind reads carry them; every cell both carry agrees.
  The isolation tiles of 191 (2208) and 192 (2124) are far above their paragraphs (768 and 724), and are left out as at SitReps 181, 182, 184 and 186 to 190 (#1266).
  193's tile (1161) is 96 above its paragraphs (1065), with Nord-Ubangi and Sud-Ubangi silent, so it is kept, as SitRep 183's 1055 against 1000 was.
  That gives 193 an `isolation_history` entry and lets the province counts of 191 to 193 enter the care blocks.
  SitRep 192's Haut-Uélé paragraph repeats 191's census (80 patients, 34 confirmés et 46 suspects, 43 %, 51 % and 34 %) with new flows (13 admissions and 7 sorties, which 80 + 13 - 7 does not close), as SitRep 176's Ituri and Nord-Kivu paragraphs repeated 175's, so it is in `STALE`.
  SitRep 192's Ituri paragraph prints 68 patients at 32 % (7 admissions, 74 sorties), and SitRep 193 prints 347 at the same 32 % (84 admissions, 84 sorties), so its 68 cannot close to 193's opening census and is in `MISPRINTED`.
  Ituri's census falls from 611 on SitRep 190 to 347 on SitRep 193 with no paragraph on 191, which is recorded in #1266 rather than as a break.
  Nord-Kivu 191 prints `taux d'occupation de 73 % (378/519 lits)` for the CTE/CT against 597 patients, so the effective-beds rule gives 818, as it did at SitReps 183 to 188.
  SitRep 192's Tshopo paragraph prints 8 patients, `taux Global de 20 % à 38,9 %` and 7/18, 7/32 and 1/4 lits, which count 15 occupied beds, and no bed count is recorded.
  SitRep 193's Haut-Uélé paragraph prints a global rate of `4 %` beside 54 % and 33 %, which it cannot lie outside, and no bed count, so the rate is recorded as printed and feeds no block.
  Ituri's paragraph on 194 prints 335 patients at 31 %, close to 193's 347 at 32 % and far from 192's 68, which supports leaving the 68 out.
  194's tile (1092) is 22 above its paragraphs (1070, Sud-Kivu silent), so it is kept like 193's.
  194's laboratory bullets sum to the page-1 514 (Nord-Kivu 241, Ituri 211, Haut-Uélé 59, Bas-Uélé 3), but `scripts/scan_province_lab.jl` leaves it out, so its row comes from the two blind reads; Nord-Ubangi and Tshopo print no analysed count.
  194's Sud-Ubangi paragraph prints 4 patients with `8,3 % (5/60)`, recorded as printed, and Nord-Kivu's 601 patients at the CTE/CT rate of 72,4 % (`376/519 lits`) give 830 effective beds.
  Tableau 3 of 193 prints blank received and validated cells in the Nord-Ubangi row with the total printed, and Nord-Ubangi validated 4 and 5 on SitReps 191 and 192, so 193's 562 stays in `suspected_daily_history`, as SitRep 148's 473 did with Sud-Ubangi ND.
  SitRep 191's Haut-Uélé vaccination line gives 86,7 % `(soit 4 428 personnes ...)` and 3 839 doses given; SitRep 192 prints `3 839 PPL ont été vaccinés sur 4 428 personnes pré-enregistrées`, so 3 839 is the persons vaccinated in `candidate_signals.csv`.
  SitRep 193's Tableau 5 prints Ituri travellers at 102 883 and Haut-Uélé at 65 423 against 158 965 and 38 002 the day before, and the Ituri narrative gives 177 053; the table is recorded as printed.
- **SitReps 195 to 197 (25 to 27 November)**: cases and deaths rise by exactly the printed counts on all three (+68 and +39, +87 and +35, +78 and +47), with no harmonisation note (searched SitReps 190 to 197 for `harmonis`; the only hit is SitRep 195's `Harmonisation de la formation de 20 hygiénistes`).
  The two blind readers and the zone scanner agree on every Tableau 2 cell of the three reports, and the three vintages were appended to the committed blocks by hand, with Dakwa kept in `bas_uele.unallocated`.
  `scripts/scan_province_lab.jl` reads SitRep 195's Ituri bullet as its 232 received and misses Haut-Uélé, so the three laboratory rows come from the two blind reads.
  SitRep 195's province sum closes to page 1's 369 only with Haut-Uélé's `40 échantillons reçus`, and SitRep 197's to page 1's 566 with Tshopo's `17 prélevés et réceptionnés` and Bas-Uélé's `4 échantillons testés négatifs`, which are the readings taken.
  SitRep 196's Haut-Uélé bullet prints `2 échantillons analysés au total (24 sangs totaux et 2 écouvillons/swabs), révélant 3 positifs initiaux`, which contradicts itself, so Haut-Uélé contributes 0 that day and the province sum of 682 enters against page 1's 750.
  `scripts/scan_province_care.jl` takes SitRep 195's Ituri `5 sorties sans avis médical` as its discharges, where the paragraph prints `soit 53 sorties au total`; the cell is recorded in `province_care_scanned.csv` as 53, and a rescan reverts it.
  SitRep 195's Sud-Ubangi paragraph prints `4 cas suspects ... (2 à Zongo et 4 à Mbaya)`, and SitRep 197's Haut-Uélé paragraph prints 132 patients after 75 on SitRep 196 with 5 admissions and 3 sorties, so both counts are in `MISPRINTED`.
  SitRep 197's Sud-Ubangi census repeats SitRep 196's sentence word for word (`6 patients suspects hospitalisés aux lits (2 à Zongo et 4 à Mbaya)`; `2 à Zongo et 4 à Mbaya` appears in SitReps 195 to 197 only, searched over every cached report), so it is in `STALE`.
  The isolation tiles are kept: 195's 1248 is 2 above its paragraphs, 196's 1183 equals them, and 197's 1160 is 78 above its paragraphs without Haut-Uélé, about Haut-Uélé's balanced 77.
  SitRep 196's Nord-Ubangi `32 lits de suspects` cover the suspect beds only and are not counted as its beds; SitRep 197's `35 lits sont montés au total` are.
  SitRep 197's Nord-Kivu paragraph prints `67,6 % (380/562 lits)` against 607 patients (519 beds on SitRep 194), so the effective-beds rule gives 898, and Tshopo prints `14/44 lits` (40 before).
  No care paragraph from 194 to 197 names a centre opening (searched for `ouvert`, `ouverture`, `tente`, `extension`, `lits suppl` and `capacit`); the logistics sections of 195 and 196 note a 48 m² tent received in Nord-Kivu, and Tshopo's 44 equals its earlier 40 plus the CT Kongakonga's 4 (`occupé à 100 % (4/4)` on 194), which may be a change in what is counted.
  SitRep 197's Tableau 3 is captioned `pour la journée du 26 novembre 2026` while its prose reads `En date du 27 novembre 2026` and every cell differs from SitRep 196's, so it is keyed to 27 November.
- **SitReps 198 and 199 (28 and 29 November)**: cases and deaths rise by exactly the printed counts on both (+64 and +31, +48 and +26), with no harmonisation note (`harmonis` has no hit in either report).
  The two blind readers and the Tableau 1 and Tableau 2 scanners agree on every cell, and both vintages were appended to the committed zone blocks by hand, with Dakwa kept in `bas_uele.unallocated`.
  `scripts/scan_province_lab.jl` exits non-zero on these bullets, as on `main`, so the two laboratory rows come from the two blind reads.
  Each province sum closes to page 1 (546 and 419) only with Tshopo's received count (`8 échantillons réceptionnés`, `32 échantillons prélevés et réceptionnés`), the reading taken on SitRep 197.
  SitRep 198's isolation tile of 1222 equals its paragraphs and is kept.
  SitRep 199's tile of 1194 is 26 below its paragraphs (1220), so it is left out, as on SitReps 179 and 180.
  No single paragraph accounts for the gap: Nord-Kivu's 699 repeats SitRep 198's `514 suspects` (in SitReps 198 and 199 only among 190 to 199), and the Nord-Kivu, Ituri and Haut-Uélé censuses each fail to follow from SitRep 198's with their own flows.
  SitRep 199's province occupancies are therefore after the last national tile and stay out of `[province_isolation_history]` until a later tile is kept.
  SitRep 198's Tableau 3 prints Nord-Kivu's row blank, and SitRep 199's prints Ituri's received and validated `Décédés` cells blank, against 80 and 81 validated Ituri dead alerts on SitReps 197 and 198, so both days are left out of `suspected_daily_history`.
  Nord-Ubangi prints `37 lits sont montés au total` on SitRep 198 (35 on 197), and the scan's 100 % and 94,7 % rates on SitReps 198 and 199 are its suspect beds and Yakoma alone, so they are blanked in `province_care_scanned.csv`; no report from 190 to 199 names a centre opening near either count (searched for `ouvert`, `ouverture` and `tente`).
  SitRep 199's Tshopo vaccination sentence (15 617 vaccinated, 104,4 %, 15 900 doses) repeats SitRep 195's after SitRep 197 printed 15 964 on 16 300 doses, so it gets no `candidate_signals.csv` row.
- **SitRep 200 (30 November)**: cases and deaths rise by exactly the printed counts (+60 and +40), with no harmonisation note (`harmonis` has no hit in SitReps 196 to 200).
  The two blind readers and the Tableau 1 and Tableau 2 scanners agree on every cell, and the vintage was appended to the committed zone blocks by hand, with Dakwa kept in `bas_uele.unallocated`.
  The province sum closes to page 1's 514 with Tshopo's `6 échantillons prélevés/réceptionnés`, the reading taken on SitReps 197 to 199, and Nord-Ubangi's 5 samples `en attente ou en cours d'analyse` contribute 0.
  `scripts/scan_province_care.jl` returns no row for SitRep 200, so the blind read carries every care cell.
  Haut-Uélé's care paragraph repeats SitRep 199's 14 admissions, 0 sortie, 0 décès, its 43, 45 and 41 % rates and its meals (`74 patients, 77 PPL`), with only its census changed to 18, which 53 + 14 - 0 does not give, so it is in `STALE`.
  `74 patients, 77 PPL` appears in SitReps 199 and 200 only among 190 to 200.
  The isolation tile of 1197 is 59 above its paragraphs (1138), and 10 above them with Haut-Uélé's balanced 67, with Sud-Kivu and Sud-Ubangi silent, so it is kept, as SitRep 197's was.
  With a tile on 30 November, SitRep 199's province occupancies, which waited after the last national tile, now enter `[province_isolation_history]`.
  Tableau 3 prints Sud-Ubangi's row blank with a total of 0, and Sud-Ubangi validated 2 suspects on SitRep 199, so 557 stays in `suspected_daily_history`, as SitRep 193's blank Nord-Ubangi cells did.
  The recovered tile rises by 30 (3421 to 3451) against the 25 printed, and the tile enters, as at SitReps 160 and 162.
  Haut-Uélé's SMSPS paragraph repeats Nord-Kivu's figures word for word (77 patients, 34 confirmés et 43 suspects, 40 accompagnants, 40 PPL, 3 membres de ménages), so neither gets a coverage row.
- **SitReps 201 to 204 (1 to 4 December)**: cases and deaths rise by exactly the printed counts on all four (+58 and +40, +66 and +47, +67 and +49, +51 and +31), with no harmonisation note (`harmonis` has no hit in SitReps 196 to 204).
  The two blind readers per report and the Tableau 1 and Tableau 2 scanners agree on every cell, and the four vintages were appended to the committed zone blocks by hand, with Dakwa kept in `bas_uele.unallocated`.
  No report from 179 to 204 prints a symptom-onset figure (`but des sympt` has no hit from 196 to 204).
  `scripts/scan_province_care.jl` and `scripts/scan_province_lab.jl` return no row for SitReps 201 to 204, so the blind reads carry every care and laboratory cell.
  The isolation tiles of 201 (1244) and 204 (1074) equal their paragraphs, and 202's (1194) is 54 above them with Bas-Uélé and Nord-Ubangi silent, so all three are kept.
  SitRep 203's tile (1117) is 8 below its paragraphs (1125) and is left out, as on SitReps 179, 180 and 199.
  SitRep 202's Ituri paragraph prints `132 cas confirmés et 223 suspects hospitalisés` with no total, and its census is taken as their sum, 355.
  SitRep 202 prints Sud-Ubangi's census (9 suspects) under the risk-communication section rather than the care section, so it gives no care row.
  SitRep 201's Nord-Ubangi `12 lits occupés sur 16` is not a province bed count, since SitReps 200 and 203 print 37 beds across Yakoma (21) and Wapinda (16), so its beds and rate are left blank.
  Page 1's analysed count differs from the province sum on three of the four days (567 against 563, 491 against 473 and 631 against 539), and the province sums enter.
  SitRep 202's page 1 counts Nord-Ubangi's 4 samples still `en cours`, and SitRep 203's counts Tshopo's 15 samples taken and Bas-Uélé's 3 received but not analysed.
  SitRep 204's laboratory bullets account for 539 of page 1's 631, and Bas-Uélé's bullet is cut off mid-sentence.
  SitRep 204's Tableau 5 repeats every cell of SitRep 203's in a new image dated 4 December, and its own PoE prose gives Nord-Kivu no alert and 105 266 travellers against the table's 2 and 105 786.
  SitRep 204 therefore gets no PoE rows in `candidate_signals.csv`, and its Tshopo vaccination sentence (15 617, 104,4 %, 15 900 doses) repeats SitRep 195's, so it gets no row either.
  The text layers of SitReps 202 and 203 carry a hidden `(1197)` under the isolation tile, SitRep 200's tile, which the page does not render (`(1197)` has no page-1 hit in SitReps 195 to 201 or 204).
- **SitRep 205 (5 December)**: cases and deaths rise by exactly the printed counts (+90 and +43), with no harmonisation note (`harmonis` has no hit in SitReps 196 to 205).
  The two blind readers and the Tableau 1 and Tableau 2 scanners agree on every cell, and the vintage was appended to the committed zone blocks by hand, with Dakwa kept in `bas_uele.unallocated`.
  No symptom-onset figure is printed (`but des sympt` has no hit from 196 to 205).
  The isolation tile (1019) is 28 above the paragraphs (991), and Haut-Uélé prints no census, only `3 repas chauds servis à 28 patients`, so the tile is kept, as on SitRep 202.
  Nord-Ubangi prints `0 cas confirmé et 9 cas suspects` with no total, and its census is taken as their sum, 9, as for Ituri on SitRep 202.
  Its `5 lits pour cas confirmés et 32 lits pour cas suspects` gives no printed total, so its beds are left blank.
  The scan read Sud-Ubangi's census as 0 from `0 cas confirmé hospitalisé`, and the 6 the paragraph prints (`6 suspects aux lits`, `(6/60)`) is recorded in `province_care_scanned.csv` in its place.
  The laboratory bullets sum to 582 against page 1's 443 (Nord-Kivu 291, Ituri 253, Haut-Uélé 23, Tshopo's 14 received and Nord-Ubangi 1), and the province sum enters, as on SitRep 192, whose sum also exceeded page 1.
  Bas-Uélé prints no laboratory bullet and contributes 0.
  Tableau 5 prints Haut-Uélé's travellers as 85 211 against 87 668 in its own PoE prose, and `candidate_signals.csv` records the table value.
  The Haut-Uélé vaccination count (6 099) repeats SitReps 202 to 204, while the same paragraph says a new stock of 4 000 doses at Durba vaccinated 80 people, so the count is stale and gets no `candidate_signals.csv` row.
- **SitReps 206 to 212 (6 to 12 December)**: cases and deaths rise by exactly the printed counts on every day.
  Each report prints that harmonisation of the data with Ituri and Tshopo is in progress (`Un travail sur l'harmonisation et la conciliation des données est en cours`), with no adjustment, so none is a break day.
  No symptom-onset figure is printed (`but des sympt` has no hit from 196 to 212), and no PoE table is printed (`Tableau 5` has no text hit from 205, where it was an image, and both render-based readers found none in 206 to 212).
  From SitRep 207 Tableau 3 adds `Report` columns for alerts carried from the previous day (`Report` has no hit in Tableau 3 of SitReps 195 to 206).
  Its validated and invalidated columns then cover carried and received alerts together, and `suspected_daily_history` keeps taking the validated live plus dead count.
  SitRep 208's Tableau 3 sum (654) differs from its prose (566, the table's `suspects investigués` column), and the table sum enters.
  The province care scan misreads most of the new paragraphs (blank censuses, Ituri 209's suspect rate taken as global, Tshopo 211's 57 as recoveries), so as for SitReps 200 to 204 no scan rows are appended, and the blocks rest on the blind read, checked against the two report readers.
  Sud-Ubangi's SitRep 207 paragraph repeats SitRep 205's word for word and is listed in `STALE`.
  Tshopo prints `taux d'occupation global 4/36` on SitRep 207 against 44 beds on 205 and 208 to 212, and its bed entry is the printed 36.
  The laboratory bullets of SitRep 212 carry editors' working notes (`chiffres de la veille et commentaires de travail` for Bas-Uélé), Haut-Uélé gives two sample counts, and Tshopo reports 3 new confirmed cases that Tableau 1 does not carry.
  Only the unambiguous counts enter for 12 December (Nord-Kivu 300, Ituri 241, Tshopo 11 received, 552 in all), with Haut-Uélé and Bas-Uélé contributing 0, as pending counts do.
- **SitReps 213 to 218 (13 to 18 December)**: cases and deaths rise by exactly the printed counts on every day but one.
  On SitRep 213 Nord Ubangi steps from 10 cases and 1 death to 11 and 2 (Wapinda 6/1 to 7/2) while Tableau 1 prints 0 new for it and the Tableau 2 24h cells are blank, so the national cumulative rises by 68 and 37 against the printed 67 and 36.
  No sentence in SitReps 211 to 213 mentions a Wapinda case (`wapinda` hits are the zone rows and PCI, CREC and MSF prose), and SitRep 218 says Nord-Ubangi is at its 37th day since its last confirmed case tested negative.
  The harmonised headline enters, as for SitRep 167's Yakoma step, and the `confirmed_break_dates` decision is raised in #1308.
  SitReps 213 to 217 repeat the Ituri and Tshopo harmonisation note with no adjustment; SitRep 218 drops it (`conciliation des donn` hits 206 to 217, not 200 to 205 or 218).
  No symptom-onset figure is printed (`but des sympt` has no hit from 196 to 218), and no PoE table is printed.
  From SitRep 214 the contacts table has no caption (`Tableau 4` hits every report from 200 to 213 and none from 214 to 218); its rows are unchanged.
  SitRep 216's isolation tile (1135) repeats SitRep 215's, but its care paragraphs are new and sum to it, so it is kept.
  SitRep 218's paragraphs sum to 1037 against its tile of 1036, and the tile is kept.
  Nord-Kivu prints occupied beds out of 562 (429, 430, 435 and 459 on SitReps 214 to 217) below its `aux lits` census, as on earlier reports (`[0-9]+/562` hits SitReps 203, 207 to 211 and 214 to 217); the occupied count is recorded in the `patients_isolated_normed` column, as on SitReps 208 to 211.
  On SitReps 215 and 216 the 77 % rate is printed with the occupied count (430/562 and 435/562), so the rate-implied beds of the effective-beds rule (684 / 0.77 = 888) exceed the printed 562, as on SitReps 208, 209 and 211.
  The province care scan misreads most of the new paragraphs (blank censuses, Tshopo 217's cumulative 27 deaths as a day's deaths, Sud-Ubangi 213's admissions of earlier days), so as for SitReps 200 to 212 no scan rows are appended and the blocks rest on the blind read, checked against the two report readers.
  Bas-Uélé's paragraphs do not close on SitReps 217 (79 + 5 - 5 against 84 au lit) and 218 (25 + 11 - 54); the printed end-of-day census enters.
  The laboratory scan parses SitRep 214 only (498, equal to the hand entry), and the other days are entered from both readers.
  Nord-Kivu's SitRep 214 vaccination count (9 949) is printed as doses administered and Ituri's SitRep 218 count as a range (6 235 to 6 239), so neither gets a `candidate_signals.csv` row.
- **SitRep 219 (19 December)**: cases and deaths rise by exactly the printed counts (+71, +43), with no asterisk or harmonisation note.
  The care section is numbered 2.5.1 and its paragraphs are rewritten in a new template (`Les centres ont rapporté ...`); the province care scan reads none of them, so the blocks rest on the blind read, checked against the two report readers.
  Sud-Ubangi's paragraph dates its figures to `période 08–10/12/2026`, earlier than the 11 to 13 December census SitRep 213 printed, and the surveillance section says its tables are `non actualisés à la date du jour`; it is listed in `STALE`.
  The other six paragraphs sum to the isolation tile (578 + 279 + 26 + 15 + 6 + 5 = 909).
  Ituri prints `complétude 26/28, HGR Bunia et Kasenyi injoignables`, and its 279 does not close from SitRep 218's 335 (335 + 68 - 85 = 318); the printed census enters.
  Bas-Uélé prints `taux d'occupation affiché à 0 %` with 15 patients and no bed count, so the rate feeds no block.
  Haut-Uélé's laboratory bullet prints `62 échantillons ... 55 positifs (dont 50 initiaux ...)` against no new Haut-Uélé case; SitRep 208 prints the same 55 as `55 positifs initiaux`, a cumulative count, so Haut-Uélé contributes 0 to the 24h analysed count, as does Bas-Uélé, which prints results but no analysed count.
- **SitReps 220 and 221 (20 and 21 December)**: cases and deaths rise by exactly the printed counts (+72 and +36, then +50 and +38), with no asterisk or harmonisation note.
  The `réconciliation des données` and `harmonisé` hits in both reports are coordination and nutrition prose about data quality, not a revision of the counts.
  Sud-Ubangi's SitRep 220 paragraph is a `référence 10/12` (2 suspects, 3 %), so it is listed in `STALE` as on SitRep 219; SitRep 221 prints no Sud-Ubangi or Nord-Ubangi paragraph.
  The care paragraphs sum below the isolation tile on both days (932 against 946, then 886 against 890), and the tile is kept.
  Ituri's SitRep 220 paragraph opens from `Report 279` and ends at 306 with `complétude 28/28`, after SitRep 219's 26/28, so it does not close (279 + 65 - 77 = 267); the printed census enters.
  On SitRep 221 Bas-Uélé (16 + 14 - 10 against 30, after SitRep 220's 26) and Haut-Uélé (19 + 3 - 2 against 13) do not close either, and the printed censuses enter.
  Nord-Kivu prints `446/562 global` on SitRep 221, entered as on SitRep 217: 446 normed patients and 562 beds, below its 564 `aux lits`.
  Haut-Uélé's bare sample counts enter the 24h analysed count as on SitReps 214 to 218 (20 on SitRep 220, with its 1 `positif initial`; 17 `reçus` on SitRep 221), and Tshopo's received counts as on SitReps 212, 217 and 219 (10 and 8).
- **SitReps 222 and 223 (22 and 23 December)**: cases and deaths rise by exactly the printed counts (+69 and +38, then +47 and +19), with no asterisk or harmonisation note.
  The `harmonisation` hits in both reports are coordination, laboratory and care prose about counters that disagree between slides, not a revision of the counts.
  Every province prints a care paragraph on both days, and the paragraphs sum to the isolation tile exactly (929 and 909).
  On SitRep 223 Haut-Uélé (15 + 7 - 1 against 18) and Tshopo (5 + 0 - 1 against 3) do not close, and the printed censuses enter.
  Sud-Ubangi's SitRep 223 paragraph reports no patient `en report, en admission, en sortie ou au lit sur la période du 21 au 23 décembre`, against the 2 admissions and 2 suspects au lit its SitRep 222 paragraph prints for 22 December; both censuses enter as printed, since neither is dated before its own report.
  Nord-Kivu's SitRep 223 paragraph prints `complétude 86 %, données manquantes pour Beni et Oicha`; its 570 enters, as Ituri's census did at `complétude 26/28` on SitRep 219.
  No province prints a bed total, so `bed_capacity_history` and `[province_bed_capacity_history]` get no entry; Tshopo prints per-site ratios (1/36, 2/4, 1/6, 0/4), and the scan's 2,8 % for Tshopo on SitRep 222 is the CTE Météo site rate, so it is left empty in `province_care_scanned.csv`.
  SitRep 222's Tshopo laboratory bullet prints suspect sampling (`10/35 suspects prélevés`) and a fiche de synthèse (`116 nouveaux suspects prélevés`) but no received or analysed count for the day, so Tshopo contributes 0 to the 24h analysed count and its 3 new cases (community deaths at Kabondo) are not in `tshopo_positive`.
  Bas-Uélé's SitRep 222 count is its printed `30 sang total / 3 swabs analysés` (33), and Nord-Kivu's SitRep 223 count excludes its 26 samples `en cours`.
  SitRep 223's Tshopo vaccination sentence (17 366 vaccinated, 17 500 doses, 134 remaining) repeats SitRep 222's figures, so it gets no `candidate_signals.csv` row; SitRep 223 prints no Ituri vaccination paragraph.
  SitRep 222's Nord-Kivu EDS line (`93/100 alertes reçues, 95 corps swabés`) and Tshopo's (`3 à 17 alertes du jour`) give no separable alert count, so only their swab counts enter `candidate_signals.csv`.
- **Province occupancy rates, SitReps 092, 093 and 095 (14, 15 and 17 August)**: the scan took a ward's rate where the prose prints the province's first, right after the bed count. Nord-Kivu 092 prints "165 malades ... pour 206 lits (80,1 %), l'occupation des lits pour suspects atteignant 94,3 %", Tshopo 093 "8 patients ... pour 12 lits, soit 66,7 % d'occupation (75 % pour les confirmés" and Nord-Kivu 095 "181 malades ... pour 206 lits, soit 87,9 % d'occupation, les lits suspects atteignant 103,5 %". The province rates 80.1, 66.7 and 87.9, which the blind read carries, are recorded in `province_care_scanned.csv` in place of the scan's 94.3, 75.0 and 103.5; a rescan reverts them.
- **Tshopo bed-count discrepancy, SitRep 097 (19 August)**: the prose reads "porte à 5, le nombre de patients isolés pour 14 lits (41,7 % d'occupation)", but 5/14 = 35,7% while 5/12 = 41,7%, and SitRep 096 printed exactly "5 patients ... 12 lits (41,7%)" - so 097's Tshopo patient count and rate are a verbatim carry-forward of 096 with only the lits figure changed. The rate-implied 12 (also 098's own printed value) is used and the printed 14 recorded as the discrepancy, per the convention that capacity = Fin J ÷ taux d'occupation should equal the printed `Nombre de lits` and the auditable value wins. SitReps 099 and 100 both print 14 lits with internally consistent rates (5/14 = 35,7%; 4/14 = 28,6%), so the step to 14 is real from 099 onward.
- **SitRep 097's Haut-Uélé Continuité prose is internally inconsistent**: one bullet repeats 096's sentence verbatim ("53 patients ... 52 lits des HGR de Wamba et d'Isiro ... portant la capacité provinciale à 130 lits") but prints a 44,6% rate where 53/130 = 40,8% (which is what 096 printed), and a second bullet states "Au Haut-Uélé, 4 patients sont en hospitalisation (Taux d'occupation 100,0 %)". Both blind readers flagged it independently. Neither figure feeds a fitted value: occupancy rests on the page-1 tile and the 130-lit capacity is corroborated by 096, 099 and 100.
- **PoE/PoC table expands at SitRep 100 (22 August)**: from four columns (Ituri/Nord-Kivu/Sud-Kivu/Global) to all six provinces plus Global - checked directly against 097-099, all of which carry only the three-province form. Sud-Kivu's traveller count is frozen at exactly 84 432 across 097, 098 and 099 (a stale carry-forward) and drops to 8 936 at 100, so the Global traveller count is **not** comparable across that break.
- **Printed errors recorded but not used, SitReps 098 and 099**: 098's section 1.2.1 gives "Bas Uélé 59,5% (110/233)" where 110/233 = 47,2% (the 59,5% is 097's own 131/220); 099's page-1 tile and MESSAGES CLES give a contact-tracing rate of 84,7% while its section 1.1.3 prose gives 84,4% with its own consistent 19 829/23 492. Both were flagged independently by both blind readers, are recorded as printed in `candidate_signals.csv`, and feed no fitted stream.
- **New health zones, SitRep 104 (26 August)**: Biena and Manguredjipa (Nord-Kivu) - checked directly against 090-103 for both spellings ("Biena", "Mang[ue]r[ue]djipa"), zero hits in a confirmed-case context. Both names do appear earlier (Biena in SitReps 077/078/081, Manguredjipa in 041/064) but only in RCCE/prevention-outreach prose ("émission radio de prévention à Njiapanda (ZS de Biena)", "Dans la ZS Manguredjipa: Tribune d'expression populaire") describing activity in zones with no case yet, never in a case/death table. SitRep 104 is the first vintage where either zone carries a case-table row (Biena 1 cas/1 décès, Manguredjipa 1 cas/0 décès), which is the relevant "new health zone" event for this stream.
- **Bed-capacity partial-sum changes, SitReps 104-106**: Nord-Kivu's printed capacity rises 206 → 220 (+14 lits) at SitRep 105, with no explanatory prose given (same pattern as the SitRep 102 Ituri +13 precedent); internally consistent with each vintage's own printed occupancy (105: 232/220 = 105,5% exact; 106: 236/220 = 107,3% exact), so recorded as printed. Tshopo's printed capacity rises 14 → 25 (+11 lits) at SitRep 106, likewise unexplained but internally consistent (11/25 = 44,0% exact). Haut-Uélé is silent in SitRep 105's Continuité section entirely (no admissions/sorties/occupancy of any kind, not even a rate) - a genuine non-reporting gap on the SitRep 098 precedent, so its partial-sum contribution is excluded that day rather than carried forward; it returns at SitRep 106 reprinting the same 120 lits last seen at 103. Bas-Uélé prints an occupancy rate with no raw lits figure at SitRep 105 ("1 patient confirmé est en cours de soins (Taux d'occupation : 25,0%)", implying 4 lits by division) but an explicit raw lits figure at SitRep 106 ("1 patient confirmé est en cours de soins pour 3 lits disponibles (Taux d'occupation : 33,3 %)"); per the standing convention of using only printed figures and never a value obtained by doing the division ourselves, Bas-Uélé is excluded from the partial sum at 105 and included (at 3, its first appearance in this stream) from 106. Partial sums: 104 = 978 (Ituri, unchanged) + 206 (Nord-Kivu) + 14 (Tshopo) + 120 (Haut-Uélé, implied unchanged from its own consistent 68/0,567 occupancy) = 1318; 105 = 978 + 220 + 14 = 1212 (Haut-Uélé and Bas-Uélé excluded); 106 = 978 + 220 + 25 + 120 + 3 = 1346.
- **Isolation tile excluded as a partial (not national) total, SitRep 107 (29 August)**: the page-1 `PATIENS EN ISOLEMENT/CTE` tile (619) is matched exactly by the section 1.5 province-prose sum excluding Nord-Kivu (Ituri 550 + Haut-Uélé 44 + Tshopo 10 + Sud-Kivu 15 = 619), yet Nord-Kivu is entirely absent from section 1.5 this vintage (checked directly: no admissions/sorties/isolement/lits/occupancy mention anywhere in 1.5.1 or 1.5.2) despite carrying a substantial, non-trivial occupancy both the day before (106: 236) and the day after (108: 282) - the section 4b neighbour check both precedent vintages before accepting the exclusion. This extends the SitRep 085 precedent (a page-1 tile that reconciles exactly to a sub-national quantity rather than the true national total) to a new shape: there the tile matched a single province's own count; here it matches a 4-province sum with a known-substantial province silently missing. Excluded from `isolation_history`; the raw value is recorded in `data/insp_sitrep_scanned.csv`. `bed_capacity_history` is not excluded for the same date - it follows its own independent, PECH-precedent convention (whichever provinces print a lits figure that vintage) regardless of the isolation exclusion, the same split already established at SitRep 085.
- **EDS death-alert/corpse-swab data returns to section 1.4, SitRep 108 (30 August)**: absent from SitRep 107's section 1.4 PCI/EDS entirely (checked directly: zero hits for `corps swab`/`EDS réalis`/`alertes EDS` anywhere in the report), the per-province EDS funnel figures (`eds_death_alerts`, `eds_corpses_swabbed`, `eds_investigations_performed`) reappear at 108 for Ituri, Nord-Kivu, Tshopo and Haut-Uélé (Bas-Uélé gives only a corpses-swabbed count, no alerts or investigations figure); recorded in `data/candidate_signals.csv`. Not a new signal (the series already runs from SitRep 059, see below), just an intermittent-coverage gap at 107 consistent with the series' documented patchiness.
- **First Sud-Kivu bed count, SitRep 109 (31 August)**: section 1.5 prints "Huit (8) patients sont en isolement pour 25 lits, soit un taux d'occupation global de 32,0%" (8/25 = 32,0% exact) - checked directly against 090-108, zero `Sud-Kivu`+`lits` co-occurrence hits anywhere in that range, so this is a genuine first appearance, not a relabelling (the same class of event as the SitRep 098 first-Bas-Uélé and SitRep 091 first-Nord-Kivu bed counts). `bed_capacity_history`'s partial sum (978 Ituri + 220 Nord-Kivu + 25 Sud-Kivu = 1223) happens to equal SitRep 108's own total (978 + 220 + 25, there from Tshopo) despite a different composition - flagged explicitly in that stream's `source =` string so the identical total is not mistaken for a carry-forward.
- **Isolation tile: exact partial match with weaker evidence than SitRep 107, SitRep 109 (31 August)**: the page-1 tile (830) is matched exactly by the section 1.5 province-prose sum excluding Haut-Uélé, Tshopo and Bas-Uélé (Ituri 539 + Nord-Kivu 283 + Sud-Kivu 8 = 830), echoing the SitRep 107 exclusion shape - but unlike 107, none of the three silent provinces here has a confirmed *bracketing* occupancy (a value on both the day before and the day after): Haut-Uélé's last explicit figure is three vintages back (SitRep 106, 70), Tshopo's one vintage back (SitRep 108, 7), and Bas-Uélé has never printed a current-isolement count at all, versus Nord-Kivu's confirmed 200+ on both sides at 107. Per the weaker-evidence precedent (SitReps 095/104/105/108: silent provinces, tile used, gap recorded as a PR note) rather than the strong-evidence exclusion at 107, the tile (830) is used and the exact match recorded as a coincidence worth flagging, not resolved further.
- **Three mirror disagreements settled against the primary PDFs, SitReps 086, 089 and 103**: `scripts/confirm_insp_data.jl` surfaced four scan-vs-mirror gaps in already-committed history (issue #624).
  All three dates were re-read from the SitRep's own PDF and swept against the neighbouring vintages; the committed scan is right in every case and `observations.toml` is unchanged.
  Each is recorded in the script's `KNOWN_MIRROR_ERRORS` table with both values, so the check passes without suppressing anything undocumented, and a stale entry fails the run.
  **2026-08-08 (SitRep 086), cases and deaths, mirror 4209/1916 against our 4294/1960**: the mirror's 08-08 row is SitRep 085's content filed under its publication date rather than its reporting date (085 reports 07 August, published 08 August; 086 reports 08 August, published 09 August).
  The mirror carries no 05-07 August rows at all in that window, so 086's own reporting date was lost rather than contradicted.
  SitRep 086's page-1 headline gives 4294 and 1960, and its province rows sum to exactly that (3704+480+98+9+3 = 4294; 1584+326+44+5+1 = 1960), so headline and table agree independently.
  **2026-08-11 (SitRep 089), cases, mirror 4566 against our 4567**: SitRep 089 prints a Total of 4566 on page 1, in the province-summary table and in the per-zone table, but its own province rows sum to 4567 (3912+528+115+9+3).
  SitRep 088's 4449 plus the printed 118 new confirmed also gives 4567, so two independent reconstructions agree against the printed total.
  The auditable-table-sum convention applies (precedents: SitReps 009, 061 and 083), so the fitted value stays 4567; the mirror took the printed headline.
  Deaths that vintage agree everywhere (1702+369+51+5+1 = 2128 = Total = headline = mirror).
  **2026-08-25 (SitRep 103), deaths, mirror 2755 against our 2744**: SitRep 103 gives 2744 in its page-1 headline, in its Total row and as its province sum (2133+512+89+8+1+1), three independent agreements.
  The value 2755 appears nowhere in SitReps 101-104, so it is a mirror transcription error with no basis in any adjacent vintage.
  This closes the cross-check the SitRep 103 addition deferred in its `source =` string.
  **The mirror is a cross-check for the national series, not a source**: it misses some of the report dates the manifest holds and carries values the PDFs settle against it, so its series is never pasted into the manifest wholesale.
  Province and health-zone values the PDF does not print follow the fallback order in the section above.
- **No break-date entry for SitRep 090's mixed-direction harmonisation (12 August)**: the open question in issue #569, resolved against the SitRep 065 precedent already recorded under `confirmed_break_dates`.
  The whole national discrepancy is 2 cases and 3 deaths, localised to Wamba (cases 43 → 41) and Pawa (deaths 11 → 14) in the bullet above.
  065 was deliberately left off the break-date list at 6 cases and 3 deaths, on the stated ground that both gaps sit well inside the surveillance dispersion and the increment likelihood is if anything under-fed rather than over-fed.
  090's gap is smaller than 065's on cases and equal on deaths, so the same rule excludes it; the 069 entry that is listed is 272 cases and 174 deaths, two orders of magnitude larger.
  The mixed direction changes which mechanism produced the gap, not whether it is big enough to distort the fit, so it does not by itself argue for a break day.
- **New health zone, SitRep 113 (4 September)**: Kayna (Nord-Kivu), stepping Nord-Kivu 15/34 → 16/34 and the national count 60/151 → 61/151 - checked directly against the full local PDF archive (001-115), zero hits for "Kayna" in a case/death-table context before 113.
  The name does appear once earlier, in SitRep 042's RCCE/coordination prose (a joint OMS-DPS-INRB mission "dans les ZS de Kayna, Alimbongo, Rutshuru et Rwanguba"), describing a zone with no case yet - the same pattern already documented for Biena/Manguredjipa at SitRep 104, so 113 is the first vintage where the zone carries a case-table row, the relevant "new health zone" event.
  Tableau 2's Kayna row: 1 cas cumulatif, 0 décès, 0,0% létalité, 1 nouveau cas (24h).
- **New province, SitRep 119 (10 September)**: Sud Ubangi enters as a seventh province with ZS de Bulu, 1 confirmed case that is already a death (a 23-year-old man who left Sud-Kivu on 10 July 2026). The zones-de-sante denominator moves 151 to 167 in the same report, so `62/167` is not comparable with the preceding `61/151`. Sud Ubangi appears in Tableau 1 and in the laboratory section (1 sample, 1 positive) but is absent from Prise en charge holistique, a genuine silence rather than a zero, since its only case is a death.
- **Nord-Kivu stops printing a bed count, SitRep 119 (10 September)**: 1.5 prints only `sursaturation (141,4%)` with no `lits` figure, where 115-118 carried `220 lits disponibles` in the parenthesis. Nord-Kivu therefore drops out of `bed_capacity_history` that day under the printed-values-only rule, taking the national partial sum 1368 to 1170. That is a composition change, not a capacity cut; the series already swings this far from the same cause (1346 on 28 August to 1123 on 29 August), so no break day is recorded.
- **Sud-Kivu laboratory count returns, SitRep 118 (9 September)**: section 1.3 prints "Sud Kivu : 8 échantillons reçus et testés (8 vivants), tous sont revenus négatifs", the first Sud-Kivu sample count in any laboratory section since SitRep 100 (22 August: "2 nouveaux échantillons reçus et analysés dans la ZS de Miti-Murhesa") - checked directly across the local archive 101-117, zero hits. A coverage return on an existing stream, not a new signal; it contributes 8 to `tests_analysed_daily_history` that day under the standing per-province summation.
- **PoE/PoC table drops the Bas-Uélé column, SitRep 118 (9 September)**: Tableau 4 returns to five provinces plus Global (Bas-Uélé present at 117 with 6 034 travellers) and section 1.2.2 states the reason ("absence de rapport PoE/PoC du Bas-Uélé"), so Bas-Uélé gets no `candidate_signals.csv` row that day - silent, not zero - and the Global traveller count is not comparable with 117's across the gap. The same report prints Haut-Uélé's PoE report completeness as 64,0% (7/11) where 7/11 = 63,6%, recorded as printed and used nowhere.
- **Printed occupancy-rate arithmetic errors, SitReps 112 and 115**: two independent, single-province instances this run where a Prise en charge holistique bullet's own patients/lits division does not match its own printed percentage.
  SitRep 112, Haut-Uele: "62 patients ... pour 128 lits, soit un taux d'occupation de 50,8%" - 62/128 = 48,4%, not 50,8% (which is what 65/128, the following day's SitRep 114 figure, would give).
  SitRep 115, Nord-Kivu: "262 patients ... sursaturation (123,2 % ; 220 lits disponibles)" - 262/220 = 119,1%, not 123,2%.
  Both are recorded as printed in `data/insp_sitrep_scanned.csv`; neither the patient count nor the bed-capacity figure is affected (both fitted streams use the raw counts, not the derived rate), so this is a cosmetic printed-error note in the same family as the SitRep 098/099 "printed errors recorded but not used" precedent, not a data correction.
- **insp.cd media library no longer serves several already-committed vintages' PDFs, discovered this run (15 September, SitRep 121 update)**: a full-archive `download_sitreps.jl` run against a fresh, empty local cache could not recover SitReps 083, 084 and 085 (each 404s after 5 retries at the URL the media API itself returned) or SitReps 091, 094, 095, 096, 097, 099 and 100 (absent from the media API's `search=sitrep` listing entirely - no URL was even returned to attempt). All eight numbers already carry committed rows in `data/insp_sitrep_scanned.csv` and (except 084/085, which have no onset figure) committed blocks in `data/onset_curve_scanned.csv`; this is a loss of upstream PDF availability, not a data problem, and per section 4/8's "investigate, do not commit" rule the onset-curve rebuild this run merged the fresh Julia-script output for every vintage whose PDF is still reachable with the untouched, already-committed blocks for these eight - verified empty-diff for every vintage in between, so no committed onset-curve block moved or vanished. See issue #673 (reopened this run) for the full download log and URLs attempted.
- **Tshopo bed capacity rises 25 → 31 lits, SitRep 119 (10 September)**: unexplained in prose, internally consistent with the printed occupancy (9/31 = 29,0% exact); unchanged through SitReps 120-121.
- **Sud-Kivu bed capacity reappears explicitly, SitRep 121 (12 September)**: section 1.5 prints "Dix-sept (17) patients sont en isolement pour 25 lits" (17/25 = 68,0% exact), the same raw-lits shape already seen at SitRep 114 (also 25 lits) but absent from 115-120 (checked directly: zero `Sud-Kivu`+`lits` co-occurrence hits in that range) - a return to an already-established value after a five-vintage silence, not a new signal, so it re-enters `bed_capacity_history`'s partial sum rather than being flagged as novel.
- **Bas-Uélé prints a raw isolation count for the first time in this streak, SitRep 120 (11 September)**: "6 patients demeurent en isolement" with no rate or lits figure, letting the province-prose sum match the page-1 isolation tile across all six active provinces (Sud Ubangi excluded, its only case being a death) rather than the partial, Bas-Uélé-silent sums of SitReps 113-119.
- **Nord-Kivu's "sans aucun lit disponible", SitRep 121 (12 September)**: prose describing full occupancy ("sursaturation (150,0%), sans aucun lit disponible dans les CTE/CT de Butembo et Katwa"), not a printed capacity of zero. Nord-Kivu stays excluded from `bed_capacity_history` under the printed-values-only rule, the same exclusion that has held since SitRep 119, rather than being recorded as a capacity of 0.
- **Nord-Kivu re-enters the bed-capacity partial sum with a scoped figure, SitRep 125 (16 September)**: section 1.5 prints "376 patients sont hospitalisés dont 221 dans les structures normées avec une capacité d'accueil de 228 lits, soit un taux d'occupation (96,9 %)" — the first printed raw Nord-Kivu lits figure since SitRep 118's 220, and 221/228 = 96,9% exact, but scoped to the "structures normées" hosting only 221 of the province's 376 patients rather than a whole-province stock. It is the same base 124's unprinted 94,7% rate implied (216/228), and 42,1% of the province's patients sit outside those structures per the 1.5.2 Défis text (itself a printed error: 155/376 = 41,2%, not 42,1%; recorded, used nowhere). Recorded at 228 under the standing printed-values-only rule (the SitRep 106 Bas-Uélé and SitRep 108 Nord-Kivu sursaturation-parenthetical precedents), with the scoping flagged for the maintainer: if "structures normées" is not the same basis as the pre-119 "lits disponibles" CTE/CT stock, the 228 belongs on a different series.
- **Contact-tracing rows lapsed for SitReps 122-124, backfilled this run (18 September)**: the `contact_tracing_coverage` / `contacts_seen` / `contacts_under_follow_up` rows stopped at SitRep 121 even though 122, 123 and 124 all print the section 1.1.2 per-province figures; the three vintages are backfilled in `candidate_signals.csv` from their PDFs, every printed ratio and both national sums reconciling exactly on each.
- **New health zone, SitRep 127 (18 September)**: Dungu (Haut-Uélé), 1 confirmed case that is already a death, explicitly named in the report's own FAITS SAILLANTS ("Une nouvelle zone de santé a été touchée ... notamment celle de Dungu dans la province du Haut-Uélé") - checked directly against the full local PDF archive (SitReps 001-126, excluding the three permanently-unreachable 083-085), zero hits for "Dungu" before 127.
- **National alert-volume surge, SitRep 126 (17 September)**: `Total alertes du jour` (Tableau 3) jumps from roughly 2 200 the day before to 2 819, concentrated in Ituri (1 234 alertes, up from a few hundred on recent vintages) and Nord-Kivu (1 228 alertes); the validated-suspect count `suspected_daily_history` steps correspondingly from 417 to 1 329. The table's own row sums close exactly to the printed Total Général (Vivants 2 597 + Décédés 222 = 2 819; validated 1 155 + 174 = 1 329; investigated 1 329; transferred 201), so this is an auditable, internally consistent printed value rather than a transcription artefact. SitRep 127 (18 September) partially reverts (Total alertes du jour 1 852, validated 360): Ituri's raw alert count stays elevated (1 200) but its validation rate falls sharply (232/1 200 against 951/1 234 the day before), consistent with a one-day surge in raw alert intake at 126 rather than a lasting step change in surveillance intensity.
- **Haut-Uélé bed-capacity step, SitRep 126 (17 September)**: provincial capacity rises 136 -> 138 lits (+2), unexplained in prose but internally consistent with the printed occupancy (61/138 = 44,2% exact).
- **Sud-Kivu drops out of `bed_capacity_history` and `isolation_history`, SitRep 127 (18 September)**: section 1.5 "Prise en charge holistique" carries no Sud-Kivu entry at all this vintage (silent, not a printed zero) - the same composition-change pattern already documented for Nord-Kivu at SitRep 119. The partial bed-capacity sum steps 1 437 -> 1 412 (Sud-Kivu's last printed 25 lits removed) and the isolation census steps from a six-province sum (930) to a five-province sum (909) with no discontinuity in the underlying per-province counts.
- **Bas-Uélé drops out of `isolation_history`, SitRep 128 (19 September)**: section 1.5 "Prise en charge holistique" carries no Bas-Uélé entry at all this vintage (silent, not a printed zero) - the same composition-change pattern already documented for Nord-Kivu at SitRep 119 and Sud-Kivu at SitRep 127 (Sud Ubangi is also absent from section 1.5, unchanged from 127). The isolation census steps from a five-province sum (909) to a four-province sum (886) with no discontinuity in the underlying per-province counts; `bed_capacity_history`'s own partial sum is unaffected, since Bas-Uélé has not printed a bed count since SitRep 106.

- **Nord-Kivu bed-capacity step and a printed-occupancy-rate mismatch, SitRep 130 (21 September)**: section 2.5 "Prise en charge holistique" prints "338 patients sont hospitalisés dont 274 dans les structures normées pour 308 lits, soit un taux d'occupation de 66,2 %", in the same sentence as "Le CTE de Matanda (ZS de Katwa) a été officiellement ouvert" - the newly-opened CTE plausibly explains the scoped capacity stepping 228 (unchanged since SitRep 125) to 308 lits (+80), so `bed_capacity_history`'s partial sum is recorded at 1015+308+138+31 = 1492. The printed occupancy rate itself does not close against the printed count/lits (274/308 = 88,9 %, not 66,2 %) - a genuine source-document arithmetic discrepancy, checked directly (not a transcription slip on our side) and recorded per the same printed-values-only rule already applied to SitRep 125's Défis-section 42,1 %/41,2 % mismatch. The stream tracks the lits figure (308), which is unaffected by which rate is correct.
- **New health zone, SitRep 141 (2 October)**: Alimbongo (Nord-Kivu), 4 cases and 2 deaths, named in the report as a `Nouvelle zone de sante touchee`, stepping Nord-Kivu 16/34 to 17/34 and the national count 63/167 to 64/167.
  Checked against the whole local archive (001-141): the name appears before 141 only in SitRep 042's CREC prose ("dans les ZS de Kayna, Alimbongo, Rutshuru et Rwanguba"), a zone with no case yet, as for Kayna at 113.
- **Isolation tile excluded as a partial total, SitRep 137 (28 September)**: the page-1 tile (759) equals the section 2.5 sum of Ituri, Nord-Kivu, Tshopo and Bas-Uele, while Haut-Uele, silent that day, held 68 patients the day before and 70 the day after.
  This is the bracketed shape of the SitRep 107 exclusion, so 137 is left out of `isolation_history` and its raw value kept in `insp_sitrep_scanned.csv`.
- **Care section renumbered, SitRep 146 (7 October)**: `Prise en charge holistique` is printed as 2.4.3 (2.4.4 at 147) under PCI/EDS, and its own subsections are numbered as its siblings (`2.4.4. Principales actions`, `2.4.5. Défis`).
  `scripts/scan_province_care.jl` reads a `Principales actions` heading as part of the section whatever its number.
  The section is otherwise unchanged, and SitRep 145 remains the one vintage since 080 without it.
- **Partial alert tables, SitReps 147 and 149 (8 and 10 October)**: Tableau 3 prints ND in every cell of the Ituri and Sud Ubangi rows, and the prose says the alerts come from four provinces.
  The validated totals (270 and 310) leave out Ituri, which validated 167 to 218 suspects a day on SitReps 145, 146 and 148, so both days are left out of `suspected_daily_history` and the raw totals kept in `insp_sitrep_scanned.csv`.
  SitRep 148 prints ND for Sud Ubangi alone, which validated 2 suspects a day on 145 and 146, so its 473 is kept.
  The contact-tracing figures of 149 cover the same four provinces.
- **New health zone with no map polygon, SitRep 147 (8 October)**: Dakwa (Bas-Uélé), 1 case and 0 deaths, named in the report's summary ('Avec l'ajout de la zone de santé de Dakwa au Bas Uélé'), stepping Bas-Uélé 3/11 to 4/11 and the national count 64/167 to 65/167.
  Checked against the whole local archive: Dakwa appears before 147 only as a PoC (113, 'PK5 Dakwa'), as 'ZS de Dakwa' in CREC prose (117), as a swab site (144) and as a transit centre (146), never in a case table.
  The Ministry of Health shapefile behind `health_zones.csv` has 11 Bas-Uélé zones (Aketi, Ango, Bili, Bondo, Buta, Ganga, Likati, Monga, Poko, Titule and Viadana) and no Dakwa, and the report still counts 11, so `build_health_zones.py` cannot place it.
  Until Dakwa is given a polygon or an alias to its parent zone, which is a decision for the maintainers, its 1 case is carried in `bas_uele.unallocated` from 8 October.
  This keeps the zone rows partitioning the province and every block at the cut-off, and it is reversed by renaming the counts once the zone has a map row.
- **Care counts that do not close, SitReps 146 to 149**: several paragraphs print a patient count and an occupancy fraction on different counts (146 Haut-Uélé 76 patients at 54/153, Tshopo 15 at 10/36; 149 Ituri 336 at 360/1 015, Haut-Uélé 68 at 45/153, Tshopo 14 at 11/36).
  The patient count enters the province isolation block and the denominator the bed block, as printed.
  SitRep 147's Bas-Uélé paragraph prints 2 patients after 10 the day before and 18 admissions with no discharge, and 26 would close the paragraphs to the national tile of 950; it is kept as printed.
  SitRep 148 repeats 147's Ituri, Nord-Kivu and Haut-Uélé counts (316, 523 and 71) with changed rates and flows, and its paragraphs sum to 951 against a tile of 946.
- **Report date misprinted, SitRep 150 (11 October)**: the header reads `Date du rapport : 12 octobre 2026`, but the report number (`N°150 /MVE-BDBV/11/10/2026`), Tableaux 1 to 4 and the prose all date the data to 11 October, and SitRep 151 also prints 12 October.
  SitRep 150 is keyed to 11 October.
- **Tableau 1 against Tableau 2, SitRep 150 (11 October)**: Tableau 1 prints Haut-Uélé 382 cases and a Total of 9 065, and the page-1 tile repeats 9065.
  Tableau 2 prints Haut-Uélé 383 (its zones sum to 383) and a Total of 9066, the prose gives 9066, and 379 + 4 and 8 978 + 88 both give the larger figures.
  The auditable 9 066 enters `confirmed_case_history` and the province blocks take the Tableau 2 province rows, as for SitRep 073.
  `scripts/scan_province_tableau1.jl` reports a table whose rows match its own Total but miss the national totals and leaves it out, as it does a table that contradicts itself.
- **One-case reattribution, SitRep 151 (12 October)**: Adja (Ituri) falls from 12 to 11 cases with no 24h entry, so Ituri steps +39 against its printed 40 and the national total +78 against 79.
  There is no asterisk or note, and deaths step by exactly the printed 29.
- **Care paragraphs, SitReps 150 and 151**: from SitRep 150 the paragraphs give the count before its split or with no verb (`Ainsi, 337 patients, soit un taux d'occupation de 33,2 %`; `382 patients (127 confirmés et 255 suspects) sont hospitalisés`), which `scripts/scan_province_care.jl` reads from this update on.
  The same change reads six earlier counts the scan had missed (132 and 134 Tshopo, 134 and 135 Bas-Uélé, 135 Nord-Kivu, 144 Haut-Uélé), each equal to the blind read, so the blocks do not change.
  SitRep 150's Bas-Uélé paragraph prints 12 admissions and no discharge but no patient count, and the other paragraphs sum to 868 against a tile of 895; the tile exceeds the sum, as at SitRep 147, and is kept.
  SitRep 151's Haut-Uélé paragraph gives `169 lits montés` against 153 at SitRep 149, with no reason printed, and the paragraphs sum to the tile of 899.
- **Partial alert table, SitRep 151 (12 October)**: Tableau 3 prints ND for Sud Ubangi alone, which validated no suspect on SitRep 150, so its 522 is kept, as at SitRep 148.
- **Stale care paragraph, SitRep 152 (13 October)**: Haut-Uélé's paragraph repeats SitRep 151's word for word (6 admissions, the deaths at Pawa and Wamba, 45 patients for 169 lits at 26,6 %), while SitRep 152's Tableau 2 records Haut-Uélé's two deaths as community deaths.
  It is a carried-forward reporting gap, so Haut-Uélé has no entry on 13 October in either province care block, through the `STALE` list in `scripts/province_care_manifest.jl`; both CSVs keep the printed values.
  The national `bed_capacity_history` follows the sum rule above and takes 410 (Nord-Kivu 374 + Tshopo 36) rather than 579, and the loader drops the day from the national capacity likelihood because Haut-Uélé holds more than 5% of the beds.
  The page-1 isolation tile of 903 is not a repeat (899 the day before) and is kept.
- **Care paragraphs, SitReps 153 and 154 (14 and 15 October)**: SitRep 153's Bas-Uélé paragraph reads `Six suspects restent isolés (Dakwa 1, Viadana 2 et Ganga 3) avec 2 confirmés (Dakwa et Ganga)`, which is read as 8, and with it the paragraphs sum to the tile of 924.
  Nord-Kivu prints 392 lits from SitRep 153 against 374 on SitReps 150 to 152, with no reason given.
  SitRep 154's paragraphs sum to the tile of 916.
- **New province, SitRep 155 (16 October)**: Nord Ubangi enters as an eighth province with ZS de Wapinda, 2 cases and 1 death, and the zone denominator moves from 167 to 178.
  Checked against the whole local archive: neither name appears before SitRep 155.
  It has its own key in the province, laboratory and zone blocks, at zero to SitRep 154, and Wapinda its own zone row (#1147).
- **Isolation tile carried forward, SitRep 155 (16 October)**: the tile of 916 is byte-identical to SitRep 154's, while Nord-Kivu, which held 464 of those 916, prints no count and its challenges say the 16 October bed and patient-movement data are missing.
  The four provinces that print sum to 445, so 16 October is left out of `isolation_history` and the raw 916 is kept in `insp_sitrep_scanned.csv`.
- **Nord-Kivu beds as a fraction, SitReps 156 to 159 (17 to 20 October)**: Nord-Kivu prints its beds only as the denominator of the CTE/CT occupancy rate, `taux d'occupation des CTE/CTde 85,1 % : (349/410)`, and gives the suspect and confirmed beds (192 and 218) the same way.
  SitRep 148 used the same form once (`(326/374)`), and the blind read took 374 there, so these are read as 410 beds and 349, 359, 332 and 340 in the CTE/CT.
  Searched every local PDF for `CTE/CT ?de [0-9]+,[0-9] % ?:? ?\([0-9]+/[0-9]+\)`: the hits are SitReps 148 and 156 to 159.
  SitRep 155 says the Musienene CTE began admitting patients on 16 October, against 392 beds at SitReps 153 and 154.
- **Care paragraphs, SitReps 156 to 158 (17 to 19 October)**: SitRep 156's Haut-Uélé paragraph prints `39 cas confirmés restent hospitalisés` and says its admissions and bed data were not transmitted; the paragraphs sum to the tile of 925.
  SitRep 157 prints no Haut-Uélé or Bas-Uélé paragraph, and the others sum to 895 against a tile of 937, which is kept, as at SitRep 147.
  From SitRep 158 Bas-Uélé counts the suspects it isolates in ESS (`portant à 47 patients en isolement les 3 lits pour confirmés étant occupés`), so its count steps from 3 to 47 and then 60.
  Its `3 lits pour confirmés` cover only the confirmed patients, so they are not counted as Bas-Uélé's beds; searched every local PDF for `lits pour confirm`, which appears only in SitReps 158 and 159.
  SitReps 155 and 156 repeat SitRep 154's Bas-Uélé paragraph word for word (`aucun nouveau cas confirmé n’a été enregistré ; 3 patients restent en isolement, sans guérison ni décès notifié`), while its laboratory bullet changes from 27 samples at SitRep 154 to 26 and then 19.
  Both are listed in `STALE`, so Bas-Uélé has no entry on 16 or 17 October in the occupancy block.
  SitRep 158's 20 admissions with no sortie imply 27 patients at the start of 19 October, which SitRep 157's missing paragraph leaves unchecked against 18 October.
- **Care paragraph carried forward, SitRep 159 (20 October)**: Haut-Uélé's paragraph reads `les données de prise en charge du jour ne sont pas parvenues ; les 29 patients hospitalisés de la veille sont reportés`, so Haut-Uélé has no entry on 20 October in either province care block, through the `STALE` list.
  Searched every local PDF for `de la veille sont report`: SitRep 159 is the only hit.
  The tile of 1041 is not a repeat (1029 the day before) and is kept, although it includes the carried 29.
- **Beni revision, SitRep 160 (21 October)**: Beni (Nord-Kivu) goes from 553 cases and 365 deaths to 552 and 372 while printing 9 new cases and 8 deaths, so 10 cases and 1 death leave its cumulative.
  Nord-Kivu steps +17 cases and +11 deaths against its printed 27 and 12, the national total +61 and +40 against 71 and 41, and Nord-Kivu's touched zones drop from 17/34 to 16/34 (17/34 again at SitRep 162).
  There is no asterisk or note; the INRB-UMIE mirror carries the same 552 for 21 October.
  The printed values enter every block and no break date is added, since that is a modelling decision (#1159).
- **Care paragraphs, SitReps 160 to 162 (21 to 23 October)**: Nord-Kivu writes `468 patients sont pris en charge (161 confirmés et 307 suspects) ... de 80,7 % (331/410)`, and `scripts/scan_province_care.jl` reads `pris en charge` beside `hospitalisés` in the CTE/CT fraction form from this update on, which changes no earlier row.
  The wording appears before with no fraction (SitReps 096, 097, 111, 113 and 147).
  SitRep 160 prints no Haut-Uélé paragraph, and the others sum to 1062 against a tile of 1091, which is kept; the 29 difference equals the 29 Haut-Uélé carried at SitRep 159.
  Haut-Uélé prints 184 lits at SitRep 161 and 158 at SitRep 162, against 169 at SitRep 158, with no centre named as opening or closing.
- **Occupancy break, SitReps 158 to 163 (19 to 24 October)**: the start-of-day stock is implied from each care paragraph as the end-of-day count less the admissions plus the sorties.
  23 October (SitRep 162) is in `occupancy_break_dates`, where its numbers are given.
  SitRep 163 holds Ituri's lower level: `88 nouvelles admissions ... contre 76 sorties ... Ainsi, 422 patients` implies a start of 410 against 397.
  The 26 July Ituri -104 (SitRep 073) is not a break, since Tableau 6 `Patients au lit (J-1)` then rarely matched the previous Fin J (#489); the care-paragraph balance matched Ituri's previous count on each pair from 16 to 22 October.
  19 October (SitRep 158, 937 to 1029) is not a break.
  Of its +92, 58 is the day's admissions less sorties, with Nord-Kivu's `154 nouvelles admissions ... contre 95 sorties` closing exactly against its 450 of 18 October.
  The remaining +34 comes from Bas-Uélé (+24) and Haut-Uélé (+14), which printed no paragraph at SitRep 157, so it is confounded with the missing 18 October reports and lies above the previous count rather than below it.
- **Laboratory and recoveries, SitReps 160 and 162**: SitRep 162's page 1 prints 450 samples analysed, while its five laboratory bullets sum to 435 (Ituri 225, Nord-Kivu 179, Haut-Uélé 5, Tshopo 13, Bas-Uélé 13); the province sum enters `tests_analysed_daily_history`.
  The recovered tile rises by 23 at SitRep 160 and 11 at SitRep 162, against 32 and 28 recoveries printed that day; the tile enters `recovered_history`.
- **SitRep 163 file**: SitRep 163 (`SitRep N°163/MVE-BDBV/24/10/2026`, published 25 October) is a distinct file from SitRep 162.
- **SitRep 163 (24 October)**: Haut-Uélé's care paragraph repeats SitRep 162's word for word (15 admissions, 6 sorties, 41 patients for 158 lits at 25,9 %, 68 accompagnants and 91 PPL), and its challenges say `Au Haut-Uélé, les données de prise en charge ne sont pas remontées`, so it is listed in `STALE`.
  Searched every local PDF for `prise en charge ne sont pas remont`: SitRep 163 is the only hit.
  The national `bed_capacity_history` takes Nord-Kivu's 410 alone, since Tshopo prints no paragraph.
  The paragraphs without Haut-Uélé sum to 1009 against a tile of 1008, which is kept.
  Tableau 3 prints ND for Bas-Uélé, Tshopo and Sud Ubangi; Bas-Uélé and Tshopo validated 30 to 41 suspects a day together on SitReps 158 to 162, so its 424 is left out of `suspected_daily_history`, as at SitReps 147 and 149, and kept in `insp_sitrep_scanned.csv`.
  The vaccination paragraph repeats SitRep 162's word for word and is not recorded in `candidate_signals.csv`.
- **SitRep 164 (25 October)**: the page-1 `PATIENTS EN ISOLEMENT/CTE` tile prints its label and icon with no number, so 25 October has no entry in `isolation_history`.
  Every committed row of `insp_sitrep_scanned.csv` from SitRep 016 to 163 records a tile value.
  The care paragraphs (section 2.4.1) give Ituri 409, Nord-Kivu 497, Haut-Uélé 38 and Bas-Uélé 38, and none prints a bed count, so `bed_capacity_history` has no entry either.
  `scripts/province_care_manifest.jl` leaves a province count dated after the last national tile out of `province_isolation_history`, because the province counts are fitted as splits inside the national window, so the four counts enter once a later tile is printed.
  Nord-Kivu's paragraph reads `495 nouvelles admissions ont été enregistrées contre 82 sorties ... Ainsi, 497 patients`, which closes against SitRep 163's 495 patients only from a start of 84, and equals that count, so it cannot be the day's admissions.
  It is listed in `MISPRINTED` in `scripts/province_care_manifest.jl`, which leaves that one cell out of `province_admissions_history`; both CSVs keep the printed 495.
  Bas-Uélé prints 38 patients after 92 at SitRep 163, with 14 admissions and 8 sorties, so its start-of-day stock is 32 rather than 92.
  Tableau 3 prints ND for Ituri and Nord Ubangi, and Ituri validated 183 suspects on SitRep 163, so the 249 is left out of `suspected_daily_history`, as at SitReps 147, 149 and 163.
- **SitRep 170 (31 October)**: national confirmed deaths are printed as 5 103, 269 below SitRep 169's 5 372, against 45 deaths printed for the day.
  5 103 is SitRep 168's 5 026 plus the 32 and 45 deaths printed on 169 and 170, so the +314 Ituri harmonisation of SitRep 169 is no longer applied.
  Tableau 1 prints Ituri 3 483 without an asterisk, Tableau 2 prints the `A ventiler` row of 493 deaths again and returns Ituri's zones to the SitRep 168 basis, and the 29 October footnote is still printed under Tableau 2 without marking any cell.
  No other text in the report mentions the change: searched SitRep 170 for `harmonis`, `ajust`, `correct`, `rectif`, `revis` and the 169 totals, and the footnote is the only hit.
  `A ventiler` is printed in SitReps 160 to 168 and 170 and not in 169.
  As consecutive vintages that is +346 then −269, and the increment likelihood cannot score a fall.
  So 30 October is listed in `[skip_dates]` for `confirmed_death_history`, `province_death_history` and both zone blocks, and 31 October is recorded as printed (approved on #1191; see #1188).
  From SitRep 168 to 170 the national deaths rise 77 (= 32 + 45 printed), Ituri's 47 (= 19 + 28), and the zone rows rise 116 cases and 77 deaths with no zone falling.
  National and province cases keep 30 October, which the harmonisation did not touch.
  `scripts/scan_province_tableau1.jl` and `scripts/scan_zone_tableau2.jl` reconcile against the national blocks as written, which hold both vintages, so they read 170 as usual.
- **SitRep 171 (1 November)**: the isolation tile (961) is Ituri 355 + Nord-Kivu 541 + Tshopo 14 + Bas-Uélé 51, the sum without Haut-Uélé, whose paragraph reads `aucune donnée de prise en charge n'a été transmise pour la journée` after 29 patients on SitRep 170.
  SitRep 172 is not published, and SitRep 173 prints Haut-Uélé at 33 patients (`31 la veille`), which brackets the gap, so 1 November is left out of `isolation_history` as SitRep 137 was; the raw 961 stays in `insp_sitrep_scanned.csv`.
  `scripts/scan_province_lab.jl` leaves the vintage out because the Tshopo and Bas-Uélé bullets (`sans nouveau résultat positif`, `tous négatifs`) print no positive count, so its laboratory row was appended from the two blind reads, which sum to the page-1 464.
- **SitReps 173 and 174 (3 and 4 November)**: SitRep 172 (2 November) is not on insp.cd, so 173's cumulatives rise over two report days (cases +136, deaths +72) against its printed 62 and 34. No harmonisation note is printed on either.
  173's messages clés disagree with its page 1 and Tableau 2 (`quatre provinces`, `33 décès ... 17 communautaires`, `ZS de Beni (22 cas)`); page 1 and the tables are used, and 174 moves the 22 cases from Biena to Beni (see the health-zone section).
  Both isolation tiles equal the sum of every reporting province, and Sud-Ubangi prints `aucun patient n'est hospitalisé`, recorded as a printed 0 (its first care entry since SitRep 133; the sentence first appears in 173, checked over every cached report).
  Nord-Kivu now prints a global rate beside the CTE/CT one (`taux d'occupation global de 62,7 % (94,6 % dans les CTE/CT ; 401/424 lits)`); the care CSVs record the CTE/CT rate and normed count as on earlier vintages, so the effective beds are 634 / 0.946 = 670 and 595 / 0.908 = 655. `scripts/scan_province_care.jl` reads the global rate and misses the normed and bed counts in this wording, and misses Bas-Uélé's `40 suspects restent isolés`, so those scan cells were settled against the PDF.
  `scripts/scan_province_lab.jl` reads 173's Nord-Kivu bullet (`les laboratoires de Beni et de Butembo ont analysé 202 échantillons`) as 0 and Bas-Uélé as the 4 samples received, so 173's laboratory row was appended from the two blind reads, which sum to the page-1 441 with Bas-Uélé's 12 Viadana samples analysed at Isiro.
- **SitReps 175 and 176 (5 and 6 November)**: cases and deaths rise by exactly the printed counts on both (+62 and +37, then +76 and +35), with no harmonisation note.
  175's isolation tile (1020) is the sum of every reporting province, Nord-Ubangi included at 12 (`Au Nord-Ubangi, 12 patients (5 confirmés et 7 suspects) sont isolés à l'HGR de Wapinda`).
  It is the first Nord-Ubangi patient count: the care prose mentions isolation at the HGR de Wapinda from SitRep 163 without a count (searched every cached report for `Wapinda` beside `isol` and for `Nord.Ubangi` beside `patients` or `hospitalis`).
  175 prints beds for Nord-Kivu (434, up from 424), Tshopo (`10/40 lits`, up from 36) and Haut-Uélé (163), which sum to 637 against the tile, so 5 November has no national bed entry (issue #1190).
  176's Ituri and Nord-Kivu paragraphs repeat 175's census word for word, `la veille` figures included (344 and `341 la veille`; 578 and `595 la veille`, 394/434 lits), with only the admissions and discharges changed, so both are listed in `STALE`.
  176 also repeats 175's SMSPS, vaccination (Ituri and Nord-Kivu) and Tableau 5 text, which is not recorded in `candidate_signals.csv`, and its Bas-Uélé laboratory bullet repeats 175's `15 autres de Ganga et Viadana au laboratoire d'Isiro`.
  176's tile (1016) differs from 175's and is kept as printed, though it cannot be decomposed: Haut-Uélé prints admissions only, and Tshopo, Bas-Uélé and Nord-Ubangi print no paragraph.
  The laboratory section is headed `2.2.3 Principales actions`, which `scripts/scan_province_lab.jl` does not find, so 175's laboratory row was appended from the two blind reads; Bas-Uélé is counted as its 12 Buta samples, which close the provinces to the page-1 454, and the 15 Isiro samples are not added.
  176's bullets sum to 688 (Ituri 327, Nord-Kivu 298, Tshopo 6, Haut-Uélé 29, Bas-Uélé 28 at Buta) against the page-1 456, so the province sum enters `tests_analysed_daily_history` as at SitRep 162; its Nord-Kivu bullet prints 14 positives against 24 new Nord-Kivu cases, which is recorded as printed in `province_lab_daily_history`.
  `scripts/scan_province_care.jl` does not read Nord-Kivu's `les CTE/CT étant occupés à 90,8 % (394/434 lits)`, the `(10/40 lits)` and `(40/163 lits)` forms, Bas-Uélé's `36 suspects restent isolés` or the Nord-Ubangi sentence; those cells come from the blind read.
- **SitRep 177 (7 November)**: the report was published with the editors' review notes still in the text, six `(À l'équipe : ...)` notes; searched every cached report for `quipe :`, and SitRep 177 is the only hit.
  Two of them say a printed figure is wrong, so those cells are listed in `MISPRINTED` in `scripts/province_care_manifest.jl`: Ituri's `363 patients (130 confirmés et 228 suspects) ... (363 la veille)`, noted as `363 la veille + 79 admissions − 71 sorties = 371 et non 363 ; 130 confirmés + 228 suspects = 358`, and Nord-Kivu's `81 nouvelles admissions (6 confirmés et 73 suspects)`, noted as `6 + 73 = 79 et non 81`.
  A third sits on the page-1 samples analysed (`423 (À l'équipe : Q2)`); the laboratory bullets sum to 584 (Ituri 279, Nord-Kivu 276, Tshopo 10, Haut-Uélé 19, no Bas-Uélé bullet), which enters `tests_analysed_daily_history` as at SitReps 162 and 176.
  The isolation tile (1010) is kept as printed.
- **SitReps 180 to 184 (10 to 14 November)**: cases and deaths rise by exactly the printed counts on all five, with no harmonisation note.
  The isolation tile reads 981, 1676, 1538, 1055 and 1681 under an unchanged label.
  180's 981 is below its paragraphs (Ituri 376 + Nord-Kivu 604 + Tshopo 6 + Bas-Uélé 23 = 1009) and is left out, as at SitRep 179.
  181's, 182's and 184's are 400 to 700 above any reading of their paragraphs, by more than a silent province could hold, so they are left out too; 182 prints a paragraph for every province but Sud-Kivu and its fresh totals sum to 999.
  183's 1055 is kept: its fresh paragraphs sum to 1000, and its Haut-Uélé, Nord-Ubangi and Sud-Ubangi paragraphs and its Haut-Uélé and Nord-Ubangi laboratory bullets repeat SitRep 182's word for word (searched 180 to 184 for each repeated sentence; each appears in 182 and 183 only), so those are listed in `STALE` and the Haut-Uélé bullet contributes no analysed samples.
  181's Nord-Ubangi paragraph repeats 180's, and its Nord-Kivu paragraph prints `604 nouvelles admissions (132 confirmés et 472 suspects)`, 180's census, so that cell is in `MISPRINTED`.
  182's Nord-Kivu paragraph prints `540 patients au total aux lits` and `520 malades actuellement aux lits`; 540 is SitRep 181's count and SitRep 183 opens from `520 patients en report`, so 520 is read as the end-of-day count.
  From SitRep 183 Nord-Kivu prints `Taux global de 41% (277/434 lits occupés dans les CTE/CT)` and then `35 % (153/434 lits)` against 554 and 482 patients; the care CSVs record 434 beds, the CTE/CT count as the normed patients and the printed rate, so the effective-beds rule gives 1351 and 1377, the rate describing the CTE/CT patients only (see #1266).
  Tableau 3 prints ND across Haut-Uélé on 181 and an empty Haut-Uélé row with Nord-Kivu at 655 alerts on 182 (2150 to 2451 on the days either side), so both are left out of `suspected_daily_history`, as at SitReps 147, 149, 163 and 164; their printed totals stay in `insp_sitrep_scanned.csv`.
  Watsa (Haut-Uélé) enters Tableau 2 at SitRep 181; no cached report prints a Watsa table row before it.
- **SitReps 185 and 186 (15 and 16 November)**: cases rise by exactly the printed 56 and 72.
  SitRep 185's 25 deaths include 2 Tshopo intra-CTE deaths that Tableau 2 puts in Lubunga as `1  2**  200,0%`, footnoted `**En cours d'harmonisation`; SitRep 186 prints Tshopo 33 and Lubunga 0 with no note, so national deaths rise 37 against 39 printed.
  The phrase appears before only in SitReps 016 to 033 and 077 (searched every cached report for `cours d.harmonisation`).
  The national series does not fall. Lubunga's 2 deaths against 1 case fail the zone check, so 15 November is in `[skip_dates]` for both zone blocks; whether to skip it for `province_death_history` too is #1269.
  185's isolation tile (1681) is byte-identical to 184's and is left out; 186's (1743) is above its paragraphs (1054, every province but Sud-Kivu) and is left out too, as at SitReps 181, 182 and 184.
  Tableau 3 prints Haut-Uélé with 0 alerts and blank validated cells on both, so both are left out of `suspected_daily_history`, as at SitRep 182.
  SitRep 185's Ituri laboratory bullet splits its 238 samples into `Nouveaux échantillons : 100 testés`, `Reprélèvements : 78 testés` and `Échantillons en cours : 60 testés (53 négatifs et 7 positifs)`, the last wording found in no other cached report; all 238 carry results and are counted.
- **Laboratory, SitRep 157 (18 October)**: the Bas-Uélé bullet reads `12 nouveaux échantillons reçus au laboratoire de Buta dont 4 nouveaux échantillons ont été envoyés au laboratoire Isiro tous sont revenus négatifs`, and 12 is the count that closes the provinces to the page-1 500.
- **`candidate_signals.csv` gap at SitRep 128**: the run that added SitRep 128 recorded only `poe_*`, `eds_*`, `vaccination_*`, `smsps_confirmed_coverage` and `psea_zs_signalement_awareness` for that vintage, silently dropping `alerts_total_day`, `alerts_validated_alive`, `alerts_validated_dead_community`, `alerts_investigated`, `alert_investigation_rate`, `contacts_seen`, `contacts_under_follow_up` and `contact_tracing_coverage`, all of which had been recorded continuously through SitRep 127 and are still printed at 128 (Tableau 3 and the section 2.1.1 contact-tracing prose). This run resumes all of them from SitRep 129 onward without backfilling 128's own single-day gap; a future update could close it directly from the already-cached `SitRep_MVE_128_2026.pdf`.

## Other signals to scan for and flag (not yet fitted)

Each SitRep also prints indicators the model does not (yet) read.
On every update, scan the PDF for any such signal, and if it is present and plausibly useful, surface it in the PR under a **"Data available but not fitted (for @seabbs to consider tracking)"** heading with its current value, so the maintainer can decide whether to add a stream.
This keeps new signals from being silently dropped as the report format evolves.
Known candidates:

| Signal (SitRep location) | Note |
|---|---|
| `Taux de suivi des contacts` national % (+ Tableau 4 contacts sous suivi / vus) | Contact-tracing coverage; a surveillance-intensity signal. |
| `Alertes validées — décédées (comm.)` (Tableau 3) | Community suspect-death proxy — the candidate replacement basis for the frozen `suspected_daily_deaths_history` (needs a methodology decision, issue #431). |
| PoE/PoC screening (Tableau 5): travellers screened, alerts, corpses swabbed | Cross-border importation pressure. |
| SMSPS / PPL (Tableau 7/8): front-line-worker infections cumulative, psychosocial follow-up | Health-system-strain signals. Tableau 8's own printed total is Ituri-zones only; SitReps 069-072 carry no Nord-Kivu line at all, so the `health_worker_infections_cumulative` / `health_worker_deaths_cumulative` values recorded for those vintages are Ituri-only, not national. From SitRep 073 a narrative sentence beneath the table adds Nord-Kivu and states an explicit national cumulative (134 confirmed / 40 deaths); use the narrative total where it is given, the Tableau 8 total otherwise, and note which in `source_note`. From SitRep 077 a Haut-Uele PPL count also appears in the narrative for the first time (checked directly against 069-074, none mention it) but with no death figure, and the explicit national-total sentence stops being printed (077/078 give only the three separate province figures), so from 077 onward `source_note` records a maintainer-computed sum of whichever province figures are printed that vintage, naming them. |
| CTE bed-capacity strain (§ défis): per-province occupancy vs beds | Local saturation the single national `bed_capacity_history` cannot represent. |
| `formes sévères ou critiques` (PECH prose, §6/section 1.6) | Ituri-only clinical-severity count among isolated patients, distinct from volume signals. First seen SitRep 080; see issue #554. Absent from the SitRep 084+ brief format (no PECH-equivalent severity breakdown). |
| Symptom-onset epidemic curve (analytique figure) | Digitised separately to `onset_curve_scanned.csv`; fitted as the reporting-triangle stream (see above). |
| SMSPS (soutien psychosocial) case coverage, § 1.7 prose | First appears SitRep 095 (17 August 2026) - checked directly against the full PDF archive, zero hits before 095 for 'pilier SMSPS a couvert' or 'reinseres en communaute'. Ituri-only so far, gives the percentage of new confirmed/suspect cases and recovered patients reached by the psychosocial-support pilier. A distinct metric from the existing (currently intermittent, absent since ~083) `health_worker_infections_cumulative`/`health_worker_deaths_cumulative` signals in the row above, which the SMSPS/PPL bullet's "psychosocial follow-up" mention had never operationalised into a recorded column until now. See issue #582. From SitRep 103 (25 August) the section expands beyond Ituri to Nord-Kivu, Haut-Uele and Tshopo, but only Nord-Kivu prints an explicit "X des Y (Z%)" ratio for new-confirmed-case coverage (11/18, 61.1%); Ituri and Haut-Uele give only raw counts (25/107 and 1/22 confirmed cases covered/in follow-up respectively) with no ratio this vintage, so those are not recorded as a percentage in `candidate_signals.csv` to avoid computing an unprinted figure - a format change from the 095-097 style worth tracking if it recurs. |
| Alert-investigation throughput (Tableau 3): `Total alertes du jour`, `Alertes investiguées`, `Taux d'investigation (24 h)` | The denominator behind `Cas suspects du jour` — how much of the alert inflow was actually worked. A direct surveillance-effort covariate for suspect ascertainment; moves independently of the validated-suspect count (19–23 July: 82.6%, 84.1%, 79.5%, 79.8%). |
| Occupation table `Total admissions` (cumulative row, distinct from `Total admissions (24 h)`) | Running CTE/CT/CI admission total; a cumulative check on the fitted 24h admission inflow. |
| EDS throughput (§7, per province): death alerts, EDS investigations performed, corpses swabbed | The ascertainment funnel behind the community suspect-death count, rather than another count of it. Gives an observed denominator where the frozen stream's likelihood had to infer one, which reframes issue #431. Always §7 prose, never a table, and present from SitRep 059 — but intermittently: some vintages give both provinces, some only one, and 071 gives no numbers at all, so a missing province is not a zero. Only the both-provinces-together layout is new in 072. The 059 boundary is deliberate, not the edge of the data. 059 is where the §7 dashboard layout begins; 058 and earlier print the same quantities in narrative style with spelled-out numbers (058 gives Ituri `Trente-six (36) EDS ont été réalisés`). They are excluded because the earlier era decomposes its denominator differently — 058 reads `Soixante-huit (68) décès étaient à prendre en charge, dont 50 alertes du jour et 18 reports`, so it is unsettled whether `décès à prendre en charge` is the same field as the later `alertes de décès`, or whether `alertes du jour` is. To extend the series earlier, settle that mapping first: assuming equivalence would bury a definitional level shift inside the series, which is the failure mode #431 exists to avoid on the suspect-death stream. Not yet reconciled against Tableau 3's dead-alert total for the same day (98 against 107 on 25 July). |
| ERVEBO vaccination coverage (§1.6 "Vaccination" prose from SitRep 112, scattered §1.8 Logistique/PCI prose before that) | A ring/PPL-vaccination campaign that ramps up from a standing start, a direct intervention-coverage signal distinct from every surveillance/case-count stream. First numeric appearance SitRep 097 (19 August: "2 000 doses d'ERVEBO disponibles au pays") — checked directly against SitReps 001-096, zero hits. Three shapes of number appear across vintages, not yet standardised in the source reports themselves: national doses-available (097, 2 000), a national shipment-arrival count against an expected total (099, 21 August: "16 520 doses... sur un total de 50 120 doses attendues"), and province-level cumulative persons-vaccinated (first at 104, 26 August, Bas-Uélé 20 PPL; then 105, 27 August, Tshopo 122; a national total first appears at 112, 3 September: 1 834 = 1 375 Tshopo + 459 Bas-Uélé). Coverage is intermittent and province-specific (only Tshopo and Bas-Uélé have vaccinated so far; SitRep 113 gives Bas-Uélé's updated cumulative, 486, but Tshopo is silent that vintage rather than printing an updated figure; SitRep 114 gives Bas-Uélé 500, backfilled into `candidate_signals.csv` this run after being missed in the prior update) and the reporting basis shifts vintage to vintage (a launch-day count functions as an early cumulative total; later vintages state "cumul" explicitly), so a missing province or vintage is not a zero and the three value-shapes should not be summed against each other. Two further shapes appear at SitRep 116/117, checked directly against the full local archive (zero hits before their first appearance): a province-level doses-received figure (116, Tshopo: "3 000 doses d'ERVEBO sur 11 000 attendus", distinct from 099's national-only shipment-arrival shape) and a target-population coverage percentage (117, Tshopo: "1 582 personnes... sur 11 703 cibles TPL/PPL (14%)"). Five inconsistent shapes now, all under this one signal family; see issue #650 for the full backfill. SitRep 118 (9 September) then moves Tshopo's printed target from 11 703 to 11 000 (1 779 vaccinated, 16,2%) and raises its doses-received figure from 3 000 to 4 500, which reconciles with its own stock arithmetic (2 500 deployed + 2 000 frozen at the hub; 2 500 - 1 779 = 721 solde), so consecutive coverage percentages for this signal are not on a common denominator. |
| PSEA national zone-de-santé awareness of the reporting mechanism (§1.11 "PSEA" prose) | "41 des 119 zones de santé suivies (34,5 %) connaissent le mécanisme de signalement" — a health-system-strain/safeguarding-coverage signal, first printed at SitRep 128 (19 September 2026), checked directly against every locally reachable vintage (001-127, excluding the permanently-unreachable 083-085): zero hits anywhere for this exact national-level phrasing before 128. Distinct from a long-static Ituri-only Défis-section sentence ("seules 13 des 36 zones de santé de l'Ituri (36,1 %) connaissant le mécanisme de signalement") unchanged verbatim since at least SitRep 121, and from PSEA personnel-briefing counts (people briefed on the code of conduct), which have appeared in inconsistent shapes since SitRep 018's §4.9 — a multi-shape history parallel to the ERVEBO vaccination saga above (issue #650). Only SitRep 128's own value is recorded in `candidate_signals.csv`; a full historical backfill of the personnel-briefing family was judged disproportionate for a single daily update and is left open. See issue #797. |
| PoE/PoC cumulative alerts and confirmations (Tableau 5 row 13 `Cumul des alertes et cas confirmés`, per province) | Notified, validated (of which corpses) and confirmed alerts at entry points since the start of the response. First printed in SitRep 179 (9 November); no earlier report in the archive carries the row or the counts in prose. Series names `poe_alerts_notified_cumulative`, `poe_alerts_validated_cumulative`, `poe_corpses_validated_cumulative`, `poe_confirmed_cumulative`. Nord-Ubangi prints N/A. |

If a new indicator appears that is not in this list or the fitted table, open an issue for it rather than adding a row here.
The issue is where the case for fitting it gets made and where the discussion stays; this table is a short index, and rows added to it on a data update have had to be reverted.
Record the values in `candidate_signals.csv` in the same PR either way, so the series starts accumulating from the day the signal first appears.
Before calling anything new, moved or dropped, grep the adjacent vintages for it (`pdftotext -layout` over `sitrep_pdfs/`), because a two-reader check of one report cannot see what the neighbouring reports do.
A claim of novelty that skips this check has turned out to describe a change that had happened ten or more vintages earlier, or not at all.

Values for these signals accumulate in `candidate_signals.csv` (`signal`, `sitrep`, `report_date`, `province`, `value`, `unit`, `source_note`), one row per signal per vintage per province, so a series builds from the day a signal first appears rather than from the day someone decides to fit it.
Extend it on every update alongside the fitted streams, and open one issue per signal proposing it for fitting (one per signal, not one per vintage).
Nothing in the model reads this file.

`province` carries the reporting unit the value belongs to, one of `Ituri`, `Nord-Kivu`, `Haut-Uele`, `Tshopo`, `Sud-Kivu`, `Bas-Uele` or `Ensemble`.
Use `Ensemble` only for a national figure the report prints itself, and never for a total summed across provinces by hand.
The printed sources it comes from in this file are Tableau 5's `Global` column, Tableau 6's `Ensemble` column and the section 1.3.1 prose that gives a national figure with the province split in parentheses.
Check a candidate against the PDF rather than against the row's own arithmetic: SitRep 080's Tableau 6 drops the `Ensemble` column and puts Sud-Kivu in its place, so a note there that writes out a five-province sum is describing a total the report never printed.

An `Ensemble` row and the province rows it covers can both be present, which they are for 33 keys, so summing a `groupby(:signal, :sitrep)` double counts.
Take the `Ensemble` row where there is one, and sum the province rows only when there is not.
A province the report is silent on gets no row at all, which is what distinguishes it from a printed zero: that gets a row with `value = 0`.
Rates such as `contact_tracing_coverage` and `alert_investigation_rate` are recorded as printed and never summed.

Because coverage attaches to the (signal, vintage, province) triple rather than to a vintage, one report can give both provinces for one signal and a single province for another.
SitRep 069 does exactly that: `eds_death_alerts` and `eds_corpses_swabbed` carry Ituri and Nord-Kivu, while `eds_investigations_performed` carries Ituri alone.
Filter to a fixed province before differencing consecutive rows.
Summing across whichever provinces reported gives a series that steps for coverage reasons and reads as though it stepped for epidemiological ones.

Every value is read twice by independent readers, as for the fitted streams.
The `eds_*` rows are backfilled to SitRep 059.
See the EDS row above for why the series stops there and what would have to be settled to extend it.
Coverage across that range is uneven: Nord-Kivu appears numerically almost throughout, Ituri intermittently, Tshopo never, and 071 prints no EDS numbers at all.
Two further cautions in the notes: `EDS réalisés` exceeds the day's alerts in 060, 066 and 067, which the same vintages' carried-over `reports` explain, and the swab count is usually printed as the combined `corps swabés et sécurisés` rather than swabs alone.

After editing, validate with the loader and its invariants:

```sh
julia --project=. -e 'using BVDOutbreakSize: load_observations; \
  load_observations(); println("ok")'
julia --project=. -e 'using Pkg; Pkg.test()'   # includes test_load_observations
```
