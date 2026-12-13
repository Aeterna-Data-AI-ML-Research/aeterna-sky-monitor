# Roman known-object validation Phase A

Phase A locks the requested 19 sources before science scoring. The eleven cataloged targets use Dataset M, MAST program 1018, F146. The eight anchors reuse the checksummed Sprint B light curves. The archive retained native pixels for six anchors. The user authorized range-only recovery of pixels for the WFI02 and WFI04 quiet controls on the visits already in those two light curves.

## Run

Use a UTC run ID and the existing pinned Roman Docker image. The runner mounts RomanSweep and the repository read-only. Acquisition and catalog queries require network access. Native photometry, local-anchor reuse, assembly, and export run with network access disabled. Docker caps each container at 1.5 CPUs and 2 GiB for memory and swap, with one numerical thread.

```bash
run=$(date -u +%Y%m%dT%H%M%SZ)
runner=scripts/run_roman_known_objects_phase_a.sh
bash "$runner" plan "$run"
bash "$runner" probe "$run"
bash "$runner" acquire "$run"
bash "$runner" catalogs "$run"
bash "$runner" controls "$run"
bash "$runner" local "$run"
bash "$runner" photometry "$run"
bash "$runner" status "$run"
bash "$runner" bundle "$run"
bash "$runner" export "$run"
```

Repeat `acquire`, `controls`, `catalogs`, `local`, or `photometry` with the same run ID to resume verified checkpoints. Repeat the offline `local` and `photometry` steps after both acquisition lanes finish. The `controls` step applies to the two separately authorized targets in this roster.

## Acquisition and validation

- The checksummed official 795-visit Dataset M list limits MAST ObsCore queries to the two F146 blocks. The planner groups the rows by Level 2 observation and footprint, and the native ASDF header supplies the final detector WCS before downloading science ranges.
- The cold-target manifest has 8,093 target–visit pairs. The standalone guard estimated 623,711,324 retained bytes, passed at `max_local_disk_gb=2.0`, and failed with exit code 1 at `0.0001`. These limits are decimal GB in the planner and are stricter than the corresponding GiB limits. Including the 724 authorized control target–visit pairs raises the retained estimate to 679,508,556 bytes.
- The cold-target probes verified a 31 × 31 science, ERR, and DQ stamp for each target, including WFI13, WFI14, WFI15, and WFI17. ASDF blocks may require more transferred bytes than the size of the retained stamps. Each receipt records both the transferred bytes and the original object length.
- Acquisition automatically selects isolated, unsaturated same-detector reference stars from a wider calibration cutout and extracts their stamps across several visits. The target and its close neighbors are excluded. Disjoint reference groups supply independent ePSFs when each group has at least five stars and 25 clean stamps across multiple visits. The bundle carries the ePSFs, their checksums, and the training receipts. Insufficient support is recorded explicitly. Native photometry retains the weighted 3-pixel aperture, neighbor-subtracted rate, saturation, and failed-scene flags.
- Phase B starts from the stored WCS projection and registers the target on static native pixels from discovery visits before phased localization. The rival veto requires both a contrast above 75% of the competing source and an absolute neighbor S/N of at least 3.0. The 4σ detection and 0.450-pixel dipole limits still apply.
- The catalog freeze uses the 25-group Sprint B roster, with associations at 2″ and context out to 5″. It includes the SIMBAD variable-type whitelist and propagates positions where the catalog supplies proper motion and epoch. The raw catalog replies and audit remain outside the blind input.

The export writes `outputs/roman-known-objects-validation/<run>/phase_a/` and the anonymous `configs/known_objects_19.json`. It verifies SHA-256 checksums and SQLite integrity before publishing the local directory. Phase B should receive only the `blind_stage_b/` directory during scoring. The labeled roster and catalog evidence stay in the parent directory for later unblinding.

See the [Phase B validation replay](KNOWN_OBJECTS_PHASE_B.md) for the offline command, the centering and neighbor-veto audit, and the before-and-after results on the sealed panel.
