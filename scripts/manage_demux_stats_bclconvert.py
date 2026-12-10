#!/usr/bin/env python
DESC = """
Updates LIMS demultiplexing statistics from x_flowcells BCL Convert reports.

The script does not read laneBarcode.html. It reads
demux_realm_bclconvert_reports/{lane}/{settings}/Demultiplex_Stats and
demux_realm_bclconvert_reports/{lane}/{settings}/Quality_Metrics.

Use the same --process_lims_id, --demux_id and --log_id arguments as
manage_demux_stats.py. StatusDB credentials are read from
~/.statusdb_cred.yaml. The info/id view is queried with the sequencing
step's Run ID. Lanes with multiple settings are rejected until their
undetermined counts and potential overlapping assignments can be verified.
For multiple DS rows per LIMS sample, lane fractions are summed and index
fractions are weighted by row read counts; verify these against real reports.
CSV rows retain each DS Sample_Name and Index and require matching per-index
quality metrics when the same sample identity has multiple DS indexes.
"""

import csv
import logging
import math
import os
import re
from argparse import ArgumentParser
from shutil import move

logger = logging.getLogger("demux_logger")


def sample_name(sample_name_value):
    match = re.search(r"(P\w+_\d+)", sample_name_value or "")
    return match.group(0) if match else sample_name_value


def aggregate_bclconvert_reports(reports):
    """Return sample metrics, lane totals and per-DS-row CSV metrics."""
    if not isinstance(reports, dict) or not reports:
        raise ValueError("demux_realm_bclconvert_reports is missing or empty")

    def number(row, field):
        try:
            value = float(row[field])
        except (KeyError, TypeError, ValueError) as exc:
            raise ValueError(
                f"Missing or invalid {field} in BCL Convert report"
            ) from exc
        if not math.isfinite(value) or value < 0:
            raise ValueError(f"Invalid {field} in BCL Convert report: {value}")
        return value

    def identity(row, lane):
        try:
            row_lane = str(row["Lane"])
            name, project = row["Sample_Name"], row["Sample_Project"]
        except KeyError as exc:
            raise ValueError(f"Missing report identity field: {exc}") from exc
        if row_lane != lane or not name or not project:
            raise ValueError(f"Invalid report identity in lane {lane}: {row}")
        return name, project, row.get("SampleID", "")

    def fraction(row, field):
        value = number(row, field)
        if value > 1:
            raise ValueError(f"Expected fraction between 0 and 1 for {field}: {value}")
        return value

    aggregated, lane_totals, csv_rows = [], {}, []
    for lane_key, settings in reports.items():
        match = re.fullmatch(r"lane_(\d+)", lane_key)
        if not match or not isinstance(settings, dict) or not settings:
            raise ValueError(f"Invalid or empty lane report: {lane_key}")
        if len(settings) != 1:
            raise ValueError(
                f"Lane {lane_key} has multiple settings; overlapping assignments "
                "and undetermined counts must be verified before processing"
            )
        lane = match.group(1)
        setting_key, setting = next(iter(settings.items()))
        if not isinstance(setting, dict):
            raise ValueError(f"Invalid setting {lane_key}/{setting_key}")
        ds, qm = setting.get("Demultiplex_Stats"), setting.get("Quality_Metrics")
        if not isinstance(ds, list) or not ds or not isinstance(qm, list):
            raise ValueError(f"Missing reports for {lane_key}/{setting_key}")

        ds_by_identity = {}
        for row in ds:
            key = identity(row, lane)
            index = row.get("Index")
            if not isinstance(index, str):
                raise ValueError(f"Missing Index for {key}")
            indices = ds_by_identity.setdefault(key, set())
            if index in indices:
                raise ValueError(
                    f"Repeated sample and index in lane {lane}: {key}, {index}"
                )
            indices.add(index)

        quality = {}
        for row in qm:
            key = identity(row, lane)
            read = str(row.get("ReadNumber", ""))
            if not read.isdigit():
                continue
            indices = ds_by_identity.get(key)
            if not indices:
                raise ValueError(f"Quality_Metrics row has no matching sample: {key}")
            if len(indices) == 1:
                index = next(iter(indices))
                if "index" in row and "index2" in row:
                    quality_index = "-".join(
                        part for part in (row["index"], row["index2"]) if part
                    )
                    if quality_index != index:
                        raise ValueError(
                            f"Quality_Metrics index {quality_index!r} does not match DS for {key}"
                        )
            else:
                if "index" not in row or "index2" not in row:
                    raise ValueError(
                        f"Cannot match Quality_Metrics to an index for {key}"
                    )
                index = "-".join(part for part in (row["index"], row["index2"]) if part)
                if index not in indices:
                    raise ValueError(
                        f"Quality_Metrics index {index!r} does not match DS for {key}"
                    )
            totals = quality.setdefault((key, index), [0.0, 0.0, 0.0])
            totals[0] += number(row, "Yield")
            totals[1] += number(row, "YieldQ30")
            totals[2] += number(row, "QualityScoreSum")

        samples = {}
        lane_total = 0
        undetermined = None
        for row in ds:
            key = identity(row, lane)
            name, project, _ = key
            index = row["Index"]
            reads = number(row, "# Reads")
            if not reads.is_integer():
                raise ValueError(f"Non-integer read count for {key}")
            reads = int(reads)
            lane_total += reads
            metrics = quality.get((key, index))
            if metrics is None:
                if reads or name != "Undetermined":
                    raise ValueError(
                        f"Missing Quality_Metrics for {key}, index {index!r}"
                    )
                metrics = [0.0, 0.0, 0.0]
            bases, q30_bases, score_sum = metrics
            if q30_bases > bases or (reads and not bases):
                raise ValueError(
                    f"Inconsistent quality metrics for {key}, index {index!r}"
                )
            q30 = q30_bases / bases * 100 if bases else 0.0
            csv_rows.append(
                {
                    "Project": project,
                    "Sample": name,
                    "Lane": lane,
                    "# Reads": reads,
                    "Index": index,
                    "% >= Q30bases": q30,
                }
            )
            if name == "Undetermined":
                if undetermined is not None:
                    raise ValueError(
                        f"Multiple undetermined rows in {lane_key}/{setting_key}"
                    )
                undetermined = {"Lane": lane, "Sample": name, "ReadCount": reads}
                continue

            normalized = sample_name(name)
            existing = samples.get(normalized)
            if existing and existing["Project"] != project:
                raise ValueError(f"Ambiguous sample {normalized} in lane {lane}")
            entry = samples.setdefault(
                normalized,
                {
                    "Lane": lane,
                    "Sample": normalized,
                    "Project": project,
                    "reads": 0,
                    "lane_fraction": 0.0,
                    "perfect_weight": 0.0,
                    "mismatch_weight": 0.0,
                    "yield": 0.0,
                    "q30_yield": 0.0,
                    "quality_sum": 0.0,
                    "indices": set(),
                    "row_count": 0,
                },
            )
            entry["row_count"] += 1
            entry["reads"] += reads
            entry["lane_fraction"] += fraction(row, "% Reads")
            entry["perfect_weight"] += fraction(row, "% Perfect Index Reads") * reads
            entry["mismatch_weight"] += (
                fraction(row, "% One Mismatch Index Reads") * reads
            )
            entry["yield"] += bases
            entry["q30_yield"] += q30_bases
            entry["quality_sum"] += score_sum
            entry["indices"].add(index)

        if undetermined is None:
            raise ValueError(f"Missing Undetermined row in {lane_key}/{setting_key}")
        lane_totals[lane] = lane_total
        for entry in samples.values():
            reads, bases, indices = entry["reads"], entry["yield"], entry["indices"]
            if entry["row_count"] > 1:
                logger.warning(
                    "Sample %s in lane %s has multiple DS rows; index percentages "
                    "are weighted by row read counts. Verify this against the source reports.",
                    entry["Sample"],
                    lane,
                )
            if "" in indices and len(indices) > 1:
                raise ValueError(
                    f"Mixed indexed and no-index rows for {entry['Sample']} in lane {lane}"
                )
            entry.update(
                {
                    "Barcode sequence": ",".join(sorted(indices))
                    if indices != {""}
                    else "unknown",
                    "ReadCount": reads,
                    "% of thelane": entry["lane_fraction"] * 100,
                    "% Perfectbarcode": entry["perfect_weight"] / reads * 100
                    if reads
                    else 0.0,
                    "% One mismatchbarcode": entry["mismatch_weight"] / reads * 100
                    if reads
                    else 0.0,
                    "Yield_Gb": bases / 1e9,
                    "Ave_Q_Score": entry["quality_sum"] / bases if bases else 0.0,
                    "% >= Q30bases": entry["q30_yield"] / bases * 100 if bases else 0.0,
                }
            )
            aggregated.append(entry)
        aggregated.append(undetermined)
    return aggregated, lane_totals, csv_rows


def get_status_db(database, ddoc, view):
    import yaml
    from ibmcloudant import CouchDbSessionAuthenticator, cloudant_v1

    with open(os.path.expanduser("~/.statusdb_cred.yaml")) as config_file:
        config = yaml.safe_load(config_file)

    client = cloudant_v1.CloudantV1(
        authenticator=CouchDbSessionAuthenticator(
            config["statusdb"].get("username"),
            config["statusdb"].get("password"),
        )
    )
    client.set_service_url(f"https://{config['statusdb'].get('url')}")
    return client, database, ddoc, view


def fetch_bclconvert_reports(client, database, ddoc, view, run_id):
    if not run_id:
        raise ValueError("Sequencing step has no Run ID")
    response = client.post_view(
        db=database,
        ddoc=ddoc,
        view=view,
        key=run_id,
        include_docs=True,
    ).get_result()
    rows = response["rows"]
    if len(rows) != 1:
        raise ValueError(
            f"Expected one x_flowcells document for Run ID '{run_id}', "
            f"found {len(rows)}"
        )
    row = rows[0]
    doc = row.get("doc")
    if doc is None:
        doc = client.get_document(db=database, doc_id=row["id"]).get_result()
    if not isinstance(doc, dict):
        raise ValueError(f"Invalid x_flowcells document for Run ID '{run_id}'")
    reports = doc.get("demux_realm_bclconvert_reports")
    if not isinstance(reports, dict) or not reports:
        raise ValueError(
            f"x_flowcells document for Run ID '{run_id}' has no "
            "demux_realm_bclconvert_reports"
        )
    return reports


def get_process_stats(demux_process, lims=None):
    seq_process_types = {
        "Illumina Sequencing (NextSeq) v1.0",
        "NovaSeqXPlus Run v1.0",
        "Illumina Sequencing (MiSeq i100) v1.0",
    }
    lims = lims or getattr(demux_process, "lims", None)
    if lims is None:
        raise ValueError("No LIMS client available")
    seq_processes = lims.get_processes(
        inputartifactlimsid=demux_process.all_inputs()[0].id,
        type=seq_process_types,
    )
    if len(seq_processes) != 1:
        raise ValueError(f"Expected one sequencing step, found {len(seq_processes)}")
    seq_process = seq_processes[0]
    proc_stats = dict(list(seq_process.udf.items()))

    process_name = seq_process.type.name
    if "NovaSeqXPlus Run" in process_name:
        proc_stats["Instrument"] = "NovaSeqXPlus"
        proc_stats["Chemistry"] = seq_process.udf["Flow Cell Mode"]
    elif process_name == "Illumina Sequencing (NextSeq) v1.0":
        proc_stats["Instrument"] = "NextSeq"
        proc_stats["Chemistry"] = seq_process.udf["Chemistry"]
    elif process_name == "Illumina Sequencing (MiSeq i100) v1.0":
        proc_stats["Instrument"] = "MiSeqi100"
        raw_chem = seq_process.udf["Chemistry"]
        match = re.search(r"(5M|25M|50M|100M)", raw_chem)
        proc_stats["Chemistry"] = match.group(1) if match else raw_chem
    else:
        raise ValueError(f"Unhandled sequencing step: {process_name}")

    proc_stats["Read 1 Cycles"] = seq_process.udf["Read 1 Cycles"]
    read_2 = seq_process.udf.get("Read 2 Cycles")
    proc_stats["Read 2 Cycles"] = read_2
    proc_stats["Paired"] = bool(read_2)
    proc_stats["Read Length"] = max(
        seq_process.udf["Read 1 Cycles"],
        read_2 or 0,
    )
    proc_stats["seq_process"] = seq_process
    return proc_stats


def fill_process_fields(demux_process, process_stats):
    try:
        from .manage_demux_stats_thresholds import Thresholds
    except ImportError:
        from manage_demux_stats_thresholds import Thresholds

    thresholds = Thresholds(
        process_stats["Instrument"],
        process_stats["Chemistry"],
        process_stats["Paired"],
        process_stats["Read Length"],
    )
    if "Threshold for % bases >= Q30" not in demux_process.udf:
        thresholds.set_Q30()
        demux_process.udf["Threshold for % bases >= Q30"] = thresholds.Q30
    if "Minimum Reads per Lane" not in demux_process.udf:
        thresholds.set_exp_lane_clust()
        demux_process.udf["Minimum Reads per Lane"] = thresholds.exp_lane_clust
    if "Maximum % Undetermined Reads per Lane" not in demux_process.udf:
        thresholds.set_undet_indexes_perc()
        demux_process.udf["Maximum % Undetermined Reads per Lane"] = (
            thresholds.undet_indexes_perc
        )
    if "Run ID" not in demux_process.udf:
        demux_process.udf["Run ID"] = process_stats["Run ID"]
    if "Document Version" not in demux_process.udf:
        raise ValueError("No Document Version set. Please set one.")
    return thresholds


def sequencing_lane_result(seq_process, lane_no):
    results = [
        output
        for output in seq_process.all_outputs()
        if output.output_type == "ResultFile"
        and len(output.name.split()) >= 2
        and output.name.split()[1] == lane_no
    ]
    if len(results) > 1:
        raise ValueError(f"Multiple sequencing result files for lane {lane_no}")
    return results[0] if results else None


def prepare_sample_updates(
    demux_process, parser_struct, lane_totals, process_stats, thresholds
):
    undet_lanes = []
    if demux_process.udf.get("Lanes to include undetermined"):
        undet_lanes = [
            int(value)
            for value in re.split(
                "[ ,.]", demux_process.udf["Lanes to include undetermined"]
            )
            if value
        ]

    q30_threshold = float(demux_process.udf["Threshold for % bases >= Q30"])
    minimum_lane_reads = float(demux_process.udf["Minimum Reads per Lane"])
    maximum_undet = float(demux_process.udf["Maximum % Undetermined Reads per Lane"])
    seq_process = process_stats["seq_process"]
    paired = process_stats["Paired"]

    lane_entries = {}
    updates = []
    for entry in parser_struct:
        lane_entries.setdefault(entry["Lane"], []).append(entry)

    pools = demux_process.all_inputs()
    container_names = {pool.container.name for pool in pools}
    if len(container_names) != 1:
        raise ValueError(
            f"All input pools must be in the same flowcell: {container_names}"
        )
    container_name = next(iter(container_names))
    run_id = (
        process_stats["Reagent Cartridge ID"]
        if process_stats["Instrument"] == "NextSeq"
        else process_stats["Run ID"]
    )
    normalized_name = (
        container_name.replace("+", "-")
        if process_stats["Instrument"] == "MiSeqi100"
        else container_name
    )
    if normalized_name not in run_id:
        raise ValueError(f"Flowcell {container_name} seems unrelated to run {run_id}")

    for pool in pools:
        lane_no = (
            "1"
            if process_stats["Instrument"] == "MiSeqi100"
            else str(pool.location[1][0])
        )
        outarts = [
            io[1]["uri"]
            for io in demux_process.input_output_maps
            if io[0]["uri"].id == pool.id
            and io[1]["output-generation-type"] == "PerReagentLabel"
        ]
        if not outarts:
            raise ValueError(f"Pool in lane {lane_no} has no output samples")
        lane_entries_for_lane = lane_entries.get(lane_no, [])
        entries_by_sample = {
            entry["Sample"]: entry
            for entry in lane_entries_for_lane
            if entry["Sample"] != "Undetermined"
        }
        undetermined_entry = next(
            (
                entry
                for entry in lane_entries_for_lane
                if entry["Sample"] == "Undetermined"
            ),
            None,
        )
        lane_total = lane_totals.get(lane_no, 0)
        if lane_no not in lane_totals:
            raise ValueError(f"No BCL Convert report for lane {lane_no}")
        include_undet = int(lane_no) in undet_lanes
        no_index_lane = any(
            entry["Barcode sequence"] == "unknown"
            for entry in entries_by_sample.values()
        )

        if no_index_lane and len(entries_by_sample) != 1:
            raise ValueError(f"No-index lane {lane_no} contains multiple samples")
        if include_undet and (len(entries_by_sample) != 1 or no_index_lane):
            raise ValueError(f"Cannot include undetermined reads for lane {lane_no}")
        if not lane_total:
            raise ValueError(f"No reads detected for lane {lane_no}")
        lane_result = sequencing_lane_result(seq_process, lane_no)
        pf = lane_result.udf.get("%PF R1") if lane_result else None
        if pf is None:
            logger.warning(
                "No lane-level %%PF R1 found for lane %s; leaving %%PF empty", lane_no
            )
        expected_reads = round(
            minimum_lane_reads
            / len(outarts)
            * (
                thresholds.correction_factor_for_sample_in_pool
                if len(outarts) > 1
                else 1
            ),
            0,
        )
        for target_file in outarts:
            if len(target_file.samples) == 1:
                current_name = target_file.samples[0].name
            else:
                matching_names = [
                    sample.name
                    for sample in target_file.samples
                    if sample.name in target_file.name
                ]
                if len(matching_names) != 1:
                    raise ValueError(
                        f"Cannot determine sample for demux artifact "
                        f"'{target_file.name}'"
                    )
                current_name = matching_names[0]
            entry = entries_by_sample.get(current_name)
            if entry is None:
                raise ValueError(
                    f"BCL Convert reports mismatch. Expected sample "
                    f"'{current_name}' in lane '{lane_no}'"
                )

            reads = entry["ReadCount"]
            if include_undet:
                reads += undetermined_entry["ReadCount"]
                logger.warning("Undetermined reads included in lane %s", lane_no)
            values = {
                "# Read Pairs": reads,
                "# Reads": reads * 2 if paired else reads,
                "% of Raw Clusters Per Lane": entry["% of thelane"],
                "% Perfect Index Read": entry["% Perfectbarcode"],
                "% One Mismatch Reads (Index)": entry["% One mismatchbarcode"],
                "Yield PF (Gb)": entry["Yield_Gb"],
                "Ave Q Score": entry["Ave_Q_Score"],
                "% Bases >=Q30": entry["% >= Q30bases"],
            }
            if pf is not None:
                values["%PF"] = float(pf)

            include_reads = entry["% >= Q30bases"] >= q30_threshold and reads >= int(
                expected_reads
            )
            values["Include reads"] = "YES" if include_reads else "NO"
            updates.append(
                (target_file, values, "PASSED" if include_reads else "FAILED")
            )
            logger.info(
                "Sample %s lane %s: Q30 %.2f (minimum %.2f), read pairs %s (minimum %s), QC %s",
                current_name,
                lane_no,
                entry["% >= Q30bases"],
                q30_threshold,
                reads,
                int(expected_reads),
                "PASSED" if include_reads else "FAILED",
            )
            if not include_reads:
                logger.warning(
                    "Sample %s in lane %s failed automatic QC", current_name, lane_no
                )

        if not include_undet:
            undetermined_reads = undetermined_entry["ReadCount"]
            found_undet = undetermined_reads / lane_total * 100
            if not no_index_lane:
                if found_undet > maximum_undet:
                    logger.warning(
                        f"Undemultiplexed reads for lane {lane_no} were "
                        f"{undetermined_reads} ({found_undet:.2f}%), exceeding "
                        f"the limit"
                    )
                else:
                    logger.info(
                        f"Found {undetermined_reads} ({found_undet:.2f}%) "
                        f"undemultiplexed reads for lane {lane_no}"
                    )

    return updates


def write_demuxfile(process_stats, demux_id, parser_struct):
    fname = "{}_demuxstats_{}.csv".format(
        demux_id,
        process_stats["Flow Cell ID"],
    )
    with open(fname, "w", newline="") as csvfile:
        writer = csv.writer(csvfile)
        writer.writerow(
            [
                "Project",
                "Sample ID",
                "Lane",
                "# Reads",
                "Index",
                "Index name",
                "% of >= Q30 Bases (PF)",
            ]
        )
        for entry in parser_struct:
            reads = entry["# Reads"]
            if process_stats["Paired"]:
                reads *= 2
            writer.writerow(
                [
                    entry["Project"],
                    entry["Sample"],
                    entry["Lane"],
                    reads,
                    entry["Index"],
                    "",
                    entry["% >= Q30bases"],
                ]
            )
    return fname


def main(args):
    from genologics.config import BASEURI, PASSWORD, USERNAME
    from genologics.entities import Process
    from genologics.lims import Lims

    basic_name = f"{args.log_id}_logfile.txt"
    logger.setLevel(logging.DEBUG)
    formatter = logging.Formatter(
        "%(asctime)s - %(name)s - %(levelname)s - %(message)s"
    )
    file_handler = logging.FileHandler(basic_name)
    stream_handler = logging.StreamHandler()
    for handler in (file_handler, stream_handler):
        handler.setLevel(logging.DEBUG)
        handler.setFormatter(formatter)
        logger.addHandler(handler)
    try:
        lims = Lims(BASEURI, USERNAME, PASSWORD)
        lims.check_version()
        demux_process = Process(lims, id=args.process_lims_id)
        process_stats = get_process_stats(demux_process, lims)
        client, database, ddoc, view = get_status_db(
            args.database, args.ddoc, args.view
        )
        reports = fetch_bclconvert_reports(
            client,
            database,
            ddoc,
            view,
            process_stats["Run ID"],
        )
        parser_struct, lane_totals, csv_rows = aggregate_bclconvert_reports(reports)
        thresholds = fill_process_fields(demux_process, process_stats)
        updates = prepare_sample_updates(
            demux_process,
            parser_struct,
            lane_totals,
            process_stats,
            thresholds,
        )
        write_demuxfile(process_stats, args.demux_id, csv_rows)
        demux_process.put()
        for target_file, values, qc_flag in updates:
            if "%PF" not in values and "%PF" in target_file.udf:
                del target_file.udf["%PF"]
            for key, value in values.items():
                target_file.udf[key] = value
            target_file.qc_flag = qc_flag
            target_file.put()
        logger.info("Updated %s demultiplexing artifacts", len(updates))
    except Exception:
        logger.exception("Failed to update demultiplexing statistics")
        raise
    finally:
        for handler in (file_handler, stream_handler):
            logger.removeHandler(handler)
            handler.close()
    move(basic_name, f"{args.log_id}_logfile_{process_stats['Flow Cell ID']}.txt")


if __name__ == "__main__":
    parser = ArgumentParser(description=DESC)
    parser.add_argument("--process_lims_id", required=True, help="LIMS process ID")
    parser.add_argument("--demux_id", required=True, help="Demux CSV ID prefix")
    parser.add_argument("--log_id", required=True, help="Log file ID prefix")
    parser.add_argument(
        "--database",
        default="x_flowcells",
        help="StatusDB database name",
    )
    parser.add_argument(
        "--ddoc",
        default="info",
        help="StatusDB design document name",
    )
    parser.add_argument(
        "--view",
        default="id",
        help="StatusDB view keyed by RunInfo.Id",
    )
    args = parser.parse_args()
    main(args)
