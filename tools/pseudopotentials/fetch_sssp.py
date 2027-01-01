#!/usr/bin/env python3
"""Download checksum-pinned SSSP v2.0 and optional UPF supplements.

Without --install, retain and extract the complete original SSSP archives.
With --install, use original NC/PAW files and prepared USPPs by default.
--uspp-source original keeps the original ultrasoft files. --additional-uspp
adds PSLibrary and GBRV USPPs. --nc-core and --paw-core opt in to model core
kinetic densities and complete frozen-core orbitals, respectively.
"""

import argparse
import gzip
from hashlib import sha256
import json
import math
import os
from pathlib import Path, PurePosixPath
import re
import shutil
import tarfile
import tempfile
import urllib.request
import xml.etree.ElementTree as ET

if __package__:
    from .add_upf_full_waves import flag, mask_upf_info, top_level_spans, values
else:
    from add_upf_full_waves import flag, mask_upf_info, top_level_spans, values


def download(source, root, temporary):
    path = root / source["file"]
    if not path.exists():
        path = temporary / source["file"]
        if not path.exists():
            with urllib.request.urlopen(source["url"], timeout=120) as response:
                with path.open("wb") as output:
                    shutil.copyfileobj(response, output)
    if sha256(path.read_bytes()).hexdigest() != source["sha256"]:
        raise RuntimeError(f"Checksum mismatch: {source['file']}")
    return path


def stage_file(data, target, staging, pending):
    if target.exists():
        if target.read_bytes() != data:
            raise RuntimeError(f"Existing file differs: {target}")
    elif target in pending:
        if pending[target].read_bytes() != data:
            raise RuntimeError(f"Conflicting installation data: {target}")
    else:
        staged = staging / f"upf-install-{len(pending):04d}"
        staged.write_bytes(data)
        pending[target] = staged


def install_staged(pending):
    for target, staged in pending.items():
        target.parent.mkdir(parents=True, exist_ok=True)
        staged.replace(target)


class PreparedCollection:
    def __init__(self, root, temporary, *, paw_core=False):
        self.root, self.temporary = root, temporary
        self.paw_core = paw_core
        self.release = json.loads(
            Path(__file__)
            .with_name(
                "paw_core_release.json" if paw_core else "inverse_uspp_release.json"
            )
            .read_text()
        )
        self.destination = (
            root
            / ("prepared-paw-core" if paw_core else "prepared-uspp")
            / self.release["version"]
        )
        self.catalog_data = download(
            self.release["catalog"], root, temporary
        ).read_bytes()
        self.entries = json.loads(self.catalog_data)["entries"]
        self.originals = {}
        for row in self.entries:
            path = PurePosixPath(row["file"])
            prefix = (
                ("data", "paw-core", row["functional"])
                if paw_core
                else ("data", row["functional"])
            )
            if (
                path.is_absolute()
                or ".." in path.parts
                or path.parts[: len(prefix)] != prefix
            ):
                raise RuntimeError("Invalid prepared UPF path")
            if paw_core or row["sssp"]:
                key = (row["functional"], row["original_sha256"])
                if key in self.originals:
                    raise RuntimeError("Duplicate original UPF in release catalog")
                self.originals[key] = row

    def stage(self, rows, staging, pending):
        stage_file(
            self.catalog_data, self.destination / "catalog.json", staging, pending
        )
        for functional in sorted({row["functional"] for row in rows}):
            wanted = {
                row["file"]: row for row in rows if row["functional"] == functional
            }
            source = self.release["archives"][functional]
            archive = download(source, self.root, self.temporary)
            metadata = {"LICENSE", "README.md"}
            if self.paw_core:
                metadata.add("inputs/paw-core/qe-6.3-core-export.patch")
            else:
                metadata.add("sources.json")
            for row in wanted.values():
                if self.paw_core:
                    recipe = PurePosixPath(row["generator_input"])
                    if (
                        recipe.parts[:3] != ("inputs", "paw-core", functional)
                        or ".." in recipe.parts
                    ):
                        raise RuntimeError("Invalid PAW core generator-input path")
                    metadata.add(recipe.as_posix())
                    continue
                if row["source_library"] == "GBRV":
                    recipe = row["generator_input"]
                    if (
                        not recipe.startswith("inputs/gbrv/")
                        or ".." in PurePosixPath(recipe).parts
                    ):
                        raise RuntimeError("Invalid generator-input path")
                    metadata.update(f"{recipe}/{kind}.adat" for kind in ("ae", "ps"))
                reference = row.get("model_core_tau", {}).get("reference_file")
                if reference:
                    path = PurePosixPath(reference)
                    if (
                        path.parts[:2] != ("inputs", "core-kinetic")
                        or ".." in path.parts
                    ):
                        raise RuntimeError("Invalid core-reference path")
                    metadata.add(reference)
            prefix = self.release.get("archive_prefix", "")
            if prefix:
                prefix += "/"
            with tarfile.open(archive) as contents:
                for member in contents:
                    if not member.name.startswith(prefix):
                        continue
                    name = member.name.removeprefix(prefix)
                    if name not in wanted and name not in metadata:
                        continue
                    if not member.isfile():
                        raise RuntimeError(
                            f"Expected a regular release file: {member.name}"
                        )
                    with contents.extractfile(member) as input_file:
                        data = input_file.read()
                    if name in wanted:
                        row = wanted.pop(name)
                        if sha256(data).hexdigest() != row["sha256"]:
                            raise RuntimeError(
                                f"Prepared UPF checksum mismatch: {member.name}"
                            )
                    else:
                        metadata.remove(name)
                    stage_file(data, self.destination / name, staging, pending)
            if wanted or metadata:
                raise RuntimeError("Incomplete prepared UPF archive")


def supplement_nc_core(data, kinetic, catalog_sha256):
    """Add the matching model kinetic density without reserializing the signed NLCC."""
    # Some ONCV files wrap the XML in Begin PSP_UPF / END_PSP markers.
    start = data.index(b"<UPF")
    document = mask_upf_info(data[start : data.rindex(b"</UPF>") + 6])
    spans, end = top_level_spans(document)
    first, last = spans["PP_HEADER"]
    header = ET.fromstring(document[first:last])
    if (
        header.get("pseudo_type", "").strip().upper() != "NC"
        or not flag(header, "core_correction")
        or "PP_TAUMOD" in spans
        or "with_metagga_info" in header.attrib
        or not document[first:last].endswith(b"/>")
        or any(flag(header, key) for key in ("is_ultrasoft", "is_paw", "has_so"))
    ):
        raise ValueError("Expected an unsupplemented scalar NC header")
    density_start, density_end = spans["PP_NLCC"]
    density = values(ET.fromstring(document[density_start:density_end]))
    if (
        len(kinetic) != len(density)
        or len(kinetic) != int(header.get("mesh_size", "0"))
        or not any(kinetic)
        or any(
            not math.isfinite(t) or t < 0 or (n <= 0 and t != 0)
            for n, t in zip(density, kinetic)
        )
    ):
        raise ValueError("Invalid tabulated NC core kinetic field")
    block = (
        "\n<!-- CP2K auxiliary NLCC core kinetic model POSITIVE_AMPLITUDE\n"
        f"Source SHA256 {sha256(data).hexdigest()}\n"
        f"SSSP NC core catalog SHA256 {catalog_sha256}\n"
        "The original signed NLCC charge is retained. -->\n"
        f'<PP_TAUMOD type="real" size="{len(kinetic)}" columns="3" convention="hartree_per_volume">\n'
    )
    block += "\n".join(
        " ".join(f"{v:.17e}" for v in kinetic[i : i + 3])
        for i in range(0, len(kinetic), 3)
    )
    return (
        data[: start + last - 2]
        + b' with_metagga_info="T"'
        + data[start + last - 2 : start + end]
        + (block + "\n</PP_TAUMOD>\n").encode()
        + data[start + end :]
    )


def load_nc_core(root, staging):
    source = json.loads(Path(__file__).with_name("nc_core_release.json").read_text())
    data = download(source, root, staging).read_bytes()
    catalog = json.loads(gzip.decompress(data))
    if (
        catalog["format"] != "sssp-nc-core-v1"
        or catalog["sssp_version"] != "2.0"
        or catalog["model"] != "positive-amplitude"
        or catalog["unit"] != "hartree_per_volume"
    ):
        raise ValueError("Expected an SSSP 2.0 positive-amplitude NC core catalog")
    return source["sha256"], catalog["models"], data


def install_library(root, name, source, prepared=None, paw_core=None, nc_core=None):
    functional, table = name.split("-")
    destination = root / functional / {"eff": "efficiency", "prec": "precision"}[table]
    with tempfile.TemporaryDirectory(prefix="sssp-download-", dir=root) as temporary:
        staging = Path(temporary)
        archive = download(source, root, staging)
        names, pending, selection, replacements = set(), {}, {}, []
        core_replacements = []
        if nc_core is not None:
            catalog_sha256, models, catalog_data = nc_core
            stage_file(
                catalog_data,
                root / "prepared-nc-core" / "catalog.json.gz",
                staging,
                pending,
            )
        with tarfile.open(archive) as contents:
            for member in contents:
                if member.isdir():
                    continue
                filename = Path(member.name).name
                if (
                    not member.isfile()
                    or filename in names
                    or not (filename.endswith(".upf") or filename == "cutoffs.json")
                ):
                    raise RuntimeError(f"Unexpected archive member: {member.name}")
                names.add(filename)
                with contents.extractfile(member) as input_file:
                    data = input_file.read()
                target = destination / filename
                if filename.endswith(".upf"):
                    # Some original UPFs contain non-XML prose in PP_INFO.
                    match = re.search(
                        rb"""<PP_HEADER\b(?:[^>"']|"[^"]*"|'[^']*')*>""", data
                    )
                    if match is None:
                        raise RuntimeError(f"Missing UPF header: {filename}")
                    opening = match.group()
                    header = ET.fromstring(
                        opening if opening.endswith(b"/>") else opening[:-1] + b"/>"
                    )
                    pseudo_type = header.get("pseudo_type", "").strip().upper()
                    if pseudo_type not in ("NC", "PAW", "US", "USPP"):
                        raise RuntimeError(f"Unknown pseudopotential type: {filename}")
                    original_hash = sha256(data).hexdigest()
                    entry = {"type": pseudo_type, "original_sha256": original_hash}
                    if prepared is not None and pseudo_type in ("US", "USPP"):
                        row = prepared.originals.get((functional, original_hash))
                        if row is None or name not in row["sssp_collections"]:
                            raise RuntimeError(f"No matching prepared USPP: {filename}")
                        replacements.append(row)
                        target = prepared.destination / row["file"]
                        entry.update(sha256=row["sha256"], route=row["route"])
                    elif (
                        paw_core is not None
                        and pseudo_type == "PAW"
                        and (functional, original_hash) in paw_core.originals
                    ):
                        row = paw_core.originals[functional, original_hash]
                        core_replacements.append(row)
                        target = paw_core.destination / row["file"]
                        entry.update(
                            sha256=row["sha256"],
                            core_reference_tolerance=row["core_reference_tolerance"],
                        )
                    elif (
                        nc_core is not None
                        and pseudo_type == "NC"
                        and flag(header, "core_correction")
                    ):
                        row = models.get(original_hash)
                        if not isinstance(row, dict) or row.get("file") != filename:
                            raise RuntimeError(
                                f"No matching NC core kinetic field: {filename}"
                            )
                        model = supplement_nc_core(data, row["tau"], catalog_sha256)
                        target = root / "prepared-nc-core" / functional / filename
                        stage_file(model, target, staging, pending)
                        entry.update(
                            sha256=sha256(model).hexdigest(),
                            core_kinetic_model="positive-amplitude",
                        )
                    else:
                        stage_file(data, target, staging, pending)
                        entry["sha256"] = original_hash
                    entry["file"] = Path(
                        os.path.relpath(target, destination)
                    ).as_posix()
                    selection[filename] = entry
                else:
                    stage_file(data, target, staging, pending)
        if replacements:
            prepared.stage(replacements, staging, pending)
        if core_replacements:
            paw_core.stage(core_replacements, staging, pending)
        index = {
            "sssp_library": name,
            "sssp_archive_sha256": source["sha256"],
            "prepared_release": prepared.release["version"] if prepared else None,
            "files": selection,
        }
        if paw_core is not None:
            index["paw_core_release"] = paw_core.release["version"]
        if nc_core is not None:
            index["nc_core_catalog_sha256"] = catalog_sha256
        stage_file(
            (json.dumps(index, indent=2, sort_keys=True) + "\n").encode(),
            destination / "selection.json",
            staging,
            pending,
        )
        install_staged(pending)
    print(
        f"{name}: installed {len(selection)} UPFs, {len(replacements)} prepared USPPs to {destination}",
        flush=True,
    )


def main():
    manifest = json.loads(Path(__file__).with_name("sssp_v2_archives.json").read_text())
    libraries = {
        item["archive"]
        .removeprefix("SSSP-lib-")
        .removesuffix("-v2.tar.gz"): dict(item, file=item["archive"])
        for item in manifest["archives"]
    }
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "directory", type=Path, help="Explicit external data destination"
    )
    parser.add_argument(
        "--install",
        action="store_true",
        help="Install selected UPFs and metadata without retaining new archives",
    )
    parser.add_argument(
        "--uspp-source",
        choices=["prepared", "original"],
        help="USPP source for --install (default: prepared)",
    )
    parser.add_argument(
        "--additional-uspp",
        action="store_true",
        help="Also install non-SSSP PSLibrary and GBRV USPPs for the selected functionals",
    )
    parser.add_argument(
        "--paw-core",
        action="store_true",
        help="Supplement matching PAW files with complete frozen-core reference waves",
    )
    parser.add_argument(
        "--nc-core",
        action="store_true",
        help="Install tabulated model core kinetic densities for NC files with NLCC",
    )
    parser.add_argument(
        "--library",
        action="append",
        choices=sorted(libraries),
        help="Select a library; repeat to fetch more than one (default: all four)",
    )
    args = parser.parse_args()
    if args.uspp_source and not args.install:
        parser.error("--uspp-source requires --install")
    if args.additional_uspp and (not args.install or args.uspp_source == "original"):
        parser.error("--additional-uspp requires installation with prepared USPPs")
    if (args.paw_core or args.nc_core) and not args.install:
        parser.error("--nc-core and --paw-core require --install")
    root = args.directory.resolve()
    root.mkdir(parents=True, exist_ok=True)
    selected = list(dict.fromkeys(args.library or libraries))
    with tempfile.TemporaryDirectory(prefix="upf-download-", dir=root) as temporary:
        staging = Path(temporary)
        nc_core = load_nc_core(root, staging) if args.nc_core else None
        prepared = (
            PreparedCollection(root, staging)
            if args.install and args.uspp_source != "original"
            else None
        )
        paw_core = (
            PreparedCollection(root, staging, paw_core=True) if args.paw_core else None
        )
        for name in selected:
            source = libraries[name]
            if args.install:
                install_library(root, name, source, prepared, paw_core, nc_core)
                continue
            archive = download(source, root, staging)
            if archive.parent != root:
                archive = archive.replace(root / source["file"])
            destination = root / name
            destination.mkdir(exist_ok=True)
            with tarfile.open(archive) as contents:
                contents.extractall(destination, filter="data")
            print(f"{name}: verified and extracted to {destination}", flush=True)
        if args.additional_uspp:
            functionals = {name.split("-")[0] for name in selected}
            rows = [
                r
                for r in prepared.entries
                if not r["sssp"] and r["functional"] in functionals
            ]
            pending = {}
            prepared.stage(rows, staging, pending)
            install_staged(pending)
            print(f"Installed {len(rows)} additional, non-SSSP USPPs", flush=True)


if __name__ == "__main__":
    main()
