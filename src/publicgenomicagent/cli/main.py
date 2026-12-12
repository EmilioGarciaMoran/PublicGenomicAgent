from __future__ import annotations

import re

from pathlib import Path

import typer
from rich.console import Console
from rich.table import Table

from publicgenomicagent.env.bootstrap import bootstrap_env
from publicgenomicagent.env.micromamba import env_exists, find_micromamba
from publicgenomicagent.env.paths import ENVS_DIR, PGA_ROOT, registry_path
from publicgenomicagent.env.registry import load_registry
from publicgenomicagent.env.runtime import ToolRuntime
from publicgenomicagent.env.verify import verify_all

app = typer.Typer(help="PublicGenomicAgent — agente genómico conversacional")
env_app = typer.Typer(help="Gestión de entornos virtualizados")
tool_app = typer.Typer(help="Ejecutar herramientas bioinformáticas")
app.add_typer(env_app, name="env")
app.add_typer(tool_app, name="tool")

console = Console()


def _registry():
    return load_registry(registry_path())


def _apply_family_options(state, ped, relatedness_sites, allow_unverified, max_af=None) -> None:
    """Aplica --ped, --relatedness-sites, la excepción humana y --max-af al estado."""
    if max_af is not None:
        if not 0 < max_af < 1:
            console.print(f"[red]--max-af debe estar entre 0 y 1, no {max_af}[/red]")
            raise typer.Exit(code=2)
        state.params["max_af"] = max_af
        state.note(f"filtro de rareza: AF gnomAD v4 (global y Oriente Medio) <= {max_af}")
    if ped:
        from publicgenomicagent.tools.pedigree import find_proband, load_ped, validate_pedigree

        fids, inds = load_ped(Path(ped))
        ids = {i.sample for i in inds}
        # Los comandos de trío guardan los BAM por rol (father/mother/proband);
        # con un PED se asignan a sus IDs: probando declarado (o único afectado)
        # y sus padres según el PED. Nunca se adivina por nombre.
        roles = {"father", "mother", "proband"}
        if set(state.bams) <= roles and not set(state.bams) & ids:
            by = {i.sample: i for i in inds}
            prob = state.case.proband if state.case.proband in ids else None
            try:
                prob = prob or find_proband(inds)
            except ValueError as e:
                console.print(f"[red]PED error:[/red] {e}")
                raise typer.Exit(code=2)
            target = {"proband": prob, "father": by[prob].father, "mother": by[prob].mother}
            missing = [r for r in state.bams if target.get(r) is None]
            if missing:
                console.print(f"[red]PED error:[/red] el probando {prob} no tiene "
                              f"{' ni '.join(missing)} declarado(s) en el PED")
                raise typer.Exit(code=2)
            mapping = {role: target[role] for role in state.bams}
            state.bams = {mapping[r]: b for r, b in state.bams.items()}
            state.case.proband = prob
            if state.case.phenotype_text.get("proband") and prob not in state.case.phenotype_text:
                state.case.phenotype_text[prob] = state.case.phenotype_text.pop("proband")
            msg = ", ".join(f"{r}→{mapping[r]}" for r in sorted(mapping))
            console.print(f"[dim]BAM asignados al PED por rol: {msg}[/dim]")
            state.note(f"BAM asignados al PED por rol: {msg}")
        v = validate_pedigree(inds, fids, sequenced=set(state.bams))
        for w in v.warnings:
            console.print(f"[yellow]PED aviso:[/yellow] {w}")
        if not v.ok:
            for i in v.issues:
                console.print(f"[red]PED error:[/red] {i}")
            raise typer.Exit(code=2)
        state.case.pedigree = inds
        if state.case.proband not in {i.sample for i in inds}:
            try:
                state.case.proband = find_proband(inds)
            except ValueError as e:
                console.print(f"[red]PED error:[/red] {e}")
                raise typer.Exit(code=2)
        state.note(f"pedigrí desde PED confirmado: {Path(ped).name} "
                   f"({len(inds)} individuos; avisos: {len(v.warnings)})")
    if relatedness_sites:
        sp = Path(relatedness_sites).expanduser().resolve()
        if not sp.exists():
            console.print(f"[red]Panel de sitios no existe:[/red] {sp}")
            raise typer.Exit(code=2)
        state.references["relatedness_sites"] = sp
    if allow_unverified:
        from publicgenomicagent.agent.qc_gate import OVERRIDE_UNVERIFIABLE

        state.gate_overrides.append(OVERRIDE_UNVERIFIABLE)
        state.note("excepción humana: se acepta verificación familiar no verificable")


def _runtime():
    return ToolRuntime(_registry())


# ----------------------------- env -------------------------------------

@env_app.command("list")
def env_list() -> None:
    reg = _registry()
    table = Table(title="Entornos declarados")
    table.add_column("Entorno")
    table.add_column("Estado")
    table.add_column("Manifiesto")
    table.add_column("Descripción")
    for name, spec in reg.envs.items():
        state = "[green]creado[/green]" if env_exists(name) else "[yellow]pendiente[/yellow]"
        table.add_row(name, state, str(spec.manifest), spec.description)
    console.print(table)
    console.print(f"[dim]PGA_ROOT={PGA_ROOT}[/dim]")


@env_app.command("bootstrap")
def env_bootstrap(
    name: str = typer.Argument(..., help="Nombre del entorno a crear"),
    force: bool = typer.Option(False, "--force", "-f", help="Reconstruir aunque exista"),
) -> None:
    reg = _registry()
    console.print(f"[dim]micromamba: {find_micromamba()}[/dim]")
    msg = bootstrap_env(reg, name, force=force)
    console.print(msg)


@env_app.command("verify")
def env_verify() -> None:
    reg = _registry()
    results = verify_all(reg)
    table = Table(title="Verificación de entornos y herramientas")
    table.add_column("Entorno")
    table.add_column("Herramienta")
    table.add_column("Estado")
    table.add_column("Detalle")
    for r in results:
        color = {"ok": "green", "stale_manifest": "yellow"}.get(r.status, "red")
        table.add_row(r.env, r.tool, f"[{color}]{r.status}[/{color}]", r.detail)
    console.print(table)


# ----------------------------- tool ------------------------------------

@tool_app.command("fetch-roi")
def tool_fetch_roi(
    bam: str = typer.Option(..., "--bam", "-b", help="BAM de entrada (indexado)"),
    region: str = typer.Option(..., "--region", "-r", help="Región chr:start-end"),
    out: str = typer.Option(..., "--out", "-o", help="BAM de salida"),
) -> None:
    from publicgenomicagent.tools.base import FetchROIInput
    from publicgenomicagent.tools.fetch_roi import fetch_roi

    inp = FetchROIInput(bam_path=Path(bam), region=region, output_bam=Path(out))
    result = fetch_roi(_runtime(), inp)
    console.print(
        f"[green]OK[/green] {result.output_bam} "
        f"({result.bytes_written} bytes, índice: {result.output_bai.name})"
    )


@tool_app.command("qc")
def tool_qc(
    bam: str = typer.Option(..., "--bam", "-b", help="BAM a inspeccionar"),
    level: str = typer.Option("structural", "--level", "-l",
                              help="structural | counts | deep"),
    expected_ref: str = typer.Option(None, "--expected-ref",
                                     help=".fai de referencia esperada (opcional)"),
    expected_sample: str = typer.Option(None, "--expected-sample",
                                        help="SM esperado en el header (opcional)"),
) -> None:
    from publicgenomicagent.tools.base import QCBamInput, QCLevel
    from publicgenomicagent.tools.qc import qc_bam

    try:
        qc_level = QCLevel(level)
    except ValueError:
        console.print(f"[red]Nivel inválido:[/red] {level}. Usa structural|counts|deep")
        raise typer.Exit(code=2)

    inp = QCBamInput(
        bam_path=Path(bam),
        level=qc_level,
        expected_reference_fai=Path(expected_ref) if expected_ref else None,
        expected_sample=expected_sample,
    )
    result = qc_bam(_runtime(), inp)

    color = "green" if result.passed else "red"
    console.print(f"[{color}]{result.message}[/{color}]")

    h = result.header
    console.print(f"[bold]Header[/bold]  SO={h.sort_order}  "
                  f"refs={len(h.references)}  RG={len(h.read_groups)}  SM={h.samples}")

    if result.issues:
        console.print("\n[red]Issues[/red]")
        for i in result.issues:
            console.print(f"  [red]x[/red] {i}")
    if result.warnings:
        console.print("\n[yellow]Warnings[/yellow]")
        for w in result.warnings:
            console.print(f"  [yellow]![/yellow] {w}")

    if result.counts:
        console.print("\n[bold]Counts[/bold]")
        console.print_json(data=result.counts)

    raise typer.Exit(code=0 if result.passed else 1)


@tool_app.command("call-variants")
def tool_call_variants(
    bam: str = typer.Option(..., "--bam", "-b", help="Sub-BAM de entrada"),
    reference: str = typer.Option(..., "--reference", "-f", help="FASTA de referencia"),
    out: str = typer.Option(..., "--out", "-o", help="VCF.gz de salida"),
    region: str = typer.Option(None, "--region", "-r", help="Región chr:start-end (opcional)"),
    min_qual: int = typer.Option(20, "--min-qual", help="QUAL mínimo"),
    min_dp: int = typer.Option(5, "--min-dp", help="DP mínimo por muestra"),
) -> None:
    from publicgenomicagent.tools.base import CallVariantsInput
    from publicgenomicagent.tools.call_variants import call_variants

    inp = CallVariantsInput(
        bam_path=Path(bam),
        reference_fasta=Path(reference),
        output_vcf=Path(out),
        region=region,
        min_qual=min_qual,
        min_dp=min_dp,
    )
    result = call_variants(_runtime(), inp)
    console.print(
        f"[green]OK[/green] {result.output_vcf} "
        f"({result.variants_passing} variantes passing de "
        f"{result.variants_total}, índice: {result.output_tbi.name})"
    )


@tool_app.command("compare-vcfs")
def tool_compare_vcfs(
    baseline: str = typer.Option(..., "--baseline", "-a",
                                 help="VCF baseline (p.ej. GRCh38)"),
    candidate: str = typer.Option(..., "--candidate", "-c",
                                  help="VCF candidato (p.ej. enriquecido)"),
    out: str = typer.Option(..., "--out", "-o", help="delta.vcf.gz"),
    report: str = typer.Option(None, "--report",
                               help="delta_report.json (opcional)"),
    tsv: str = typer.Option(None, "--tsv", help="delta.tsv (opcional)"),
    sample: str = typer.Option(None, "--sample", "-s",
                               help="sample name (por defecto, el primero)"),
    ground_truth: str = typer.Option(None, "--ground-truth",
                                     help="VCF ground truth (opcional)"),
) -> None:
    from publicgenomicagent.tools.base import CompareVCFsInput
    from publicgenomicagent.tools.compare_vcfs import compare_vcfs

    inp = CompareVCFsInput(
        baseline_vcf=Path(baseline),
        candidate_vcf=Path(candidate),
        output_delta_vcf=Path(out),
        output_report=Path(report) if report else None,
        output_tsv=Path(tsv) if tsv else None,
        sample=sample,
        ground_truth_vcf=Path(ground_truth) if ground_truth else None,
    )
    result = compare_vcfs(inp)
    console.print(f"[green]OK[/green] {result.delta_vcf}")
    for k, v in result.counts.items():
        console.print(f"  {k}: {v}")
    if result.metrics.get("delta_sensitivity") is not None:
        console.print(
            f"[bold]delta sensitivity:[/bold] "
            f"{result.metrics['delta_sensitivity']:+.4f}   "
            f"[bold]delta precision:[/bold] "
            f"{result.metrics['delta_precision']:+.4f}"
        )


@tool_app.command("local-pangenome")
def tool_local_pangenome(
    cohort: str = typer.Option(..., "--cohort", "-c",
                               help="VCF de cohorte con INFO/AF"),
    reference: str = typer.Option(..., "--reference", "-f",
                                  help="FASTA de referencia del ROI (+ .fai)"),
    region: str = typer.Option(..., "--region", "-r",
                               help="Región chr:start-end"),
    out: str = typer.Option(..., "--out", "-o",
                            help="Directorio de salida"),
    min_af: float = typer.Option(0.01, "--min-af",
                                 help="Umbral de frecuencia alélica"),
    af_field: str = typer.Option("AF", "--af-field",
                                 help="Campo INFO con la frecuencia"),
    contig: str = typer.Option(None, "--contig",
                               help="Nombre del contig en el FASTA (override)"),
) -> None:
    from publicgenomicagent.tools.base import LocalPangenomeInput
    from publicgenomicagent.tools.local_pangenome import local_pangenome

    inp = LocalPangenomeInput(
        cohort_vcf=Path(cohort),
        reference_fasta=Path(reference),
        region=region,
        output_dir=Path(out),
        min_af=min_af,
        af_info_field=af_field,
        contig_name=contig,
    )
    result = local_pangenome(inp)
    console.print(f"[green]OK[/green] {result.message}")
    console.print(f"  enriched: {result.enriched_fasta}")
    console.print(f"  diff VCF: {result.diff_vcf}")
    console.print(f"  report:   {result.report_json}")
    for k, v in result.counts.items():
        console.print(f"  {k}: {v}")


@tool_app.command("build-local-graph")
def tool_build_local_graph(
    reference: str = typer.Option(..., "--reference", "-f",
                                  help="FASTA del ROI (+ .fai)"),
    cohort: str = typer.Option(..., "--cohort", "-c",
                               help="cohort VCF (con AF, SVs, etc.)"),
    out: str = typer.Option(..., "--out", "-o",
                            help="Fichero .vg de salida"),
    no_alt: bool = typer.Option(False, "--no-alt-paths",
                                help="No usar -a (desactiva alt paths)"),
    max_node: int = typer.Option(32, "--max-node-length",
                                 help="Longitud máxima de nodo (-m)"),
) -> None:
    from publicgenomicagent.tools.base import BuildLocalGraphInput
    from publicgenomicagent.tools.local_graph import build_local_graph

    inp = BuildLocalGraphInput(
        reference_fasta=Path(reference),
        cohort_vcf=Path(cohort),
        output_vg=Path(out),
        include_alt_paths=not no_alt,
        max_node_length=max_node,
    )
    result = build_local_graph(_runtime(), inp)
    console.print(f"[green]OK[/green] {result.message}")
    console.print(f"  .vg: {result.graph_vg}")
    console.print(f"  .xg: {result.graph_xg}")


@tool_app.command("align-to-graph")
def tool_align_to_graph(
    graph: str = typer.Option(..., "--graph", "-g",
                              help="Fichero .vg del grafo"),
    reads: str = typer.Option(..., "--reads", "-r",
                              help="Lecturas en FASTQ (lectura 1)"),
    reads2: str = typer.Option(None, "--reads2", help="Lectura 2 del par (opcional)"),
    bam: str = typer.Option(None, "--bam", help="BAM proyectado a la referencia lineal"),
    out: str = typer.Option(None, "--out", "-o",
                            help="GAM de salida (necesario para --pack)"),
    sample: str = typer.Option("SAMPLE", "--sample", help="Nombre de muestra en el BAM"),
    pack: str = typer.Option(None, "--pack",
                             help="Pack de cobertura (opcional)"),
    min_quality: int = typer.Option(5, "--min-quality",
                                    help="Calidad mínima para pack"),
) -> None:
    from publicgenomicagent.tools.base import AlignToGraphInput
    from publicgenomicagent.tools.local_graph import align_to_graph

    inp = AlignToGraphInput(
        graph_vg=Path(graph),
        reads_fastq=Path(reads),
        reads_fastq_2=Path(reads2) if reads2 else None,
        output_bam=Path(bam) if bam else None,
        output_gam=Path(out) if out else None,
        sample_name=sample,
        output_pack=Path(pack) if pack else None,
        pack_min_quality=min_quality,
    )
    result = align_to_graph(_runtime(), inp)
    console.print(f"[green]OK[/green] {result.message}")
    if result.bam:
        console.print(f"  BAM: {result.bam}")
    if result.gam:
        console.print(f"  GAM: {result.gam}")
    if result.pack:
        console.print(f"  pack: {result.pack}")


@tool_app.command("call-from-graph")
def tool_call_from_graph(
    out: str = typer.Option(..., "--out", "-o",
                            help="VCF de salida"),
    method: str = typer.Option("surject", "--method",
                               help="surject (bcftools sobre el BAM proyectado; descubre variantes nuevas) | "
                                    "graph_genotype (vg call; solo sitios ya presentes en el grafo)"),
    bam: str = typer.Option(None, "--bam", help="surject: BAM de align-to-graph --bam"),
    reference: str = typer.Option(None, "--reference", "-f", help="surject: FASTA de referencia"),
    min_mapq: int = typer.Option(0, "--min-mapq", help="surject: MAPQ mínimo"),
    graph: str = typer.Option(None, "--graph", "-g", help="graph_genotype: fichero .vg"),
    xg: str = typer.Option(None, "--xg", help="graph_genotype: índice .xg"),
    pack: str = typer.Option(None, "--pack", help="graph_genotype: pack de cobertura"),
    sample_name: str = typer.Option(None, "--sample-name",
                                    help="Renombrar el sample del VCF (por defecto: SAMPLE)"),
) -> None:
    from publicgenomicagent.tools.base import CallFromGraphInput
    from publicgenomicagent.tools.local_graph import call_from_graph

    p = lambda x: Path(x) if x else None  # noqa: E731
    inp = CallFromGraphInput(
        output_vcf=Path(out), method=method, bam=p(bam), reference_fasta=p(reference),
        min_mapq=min_mapq, graph_vg=p(graph), graph_xg=p(xg), pack=p(pack),
        sample_name=sample_name,
    )
    result = call_from_graph(_runtime(), inp)
    console.print(f"[green]OK[/green] {result.message}")
    console.print(f"  VCF: {result.vcf}")
    if result.vcf_tbi.name:
        console.print(f"  TBI: {result.vcf_tbi}")


@tool_app.command("mendelian-filter")
def tool_mendelian_filter(
    vcf: str = typer.Option(..., "--vcf", "-i",
                            help="VCF del trío"),
    out: str = typer.Option(..., "--out", "-o",
                            help="Directorio de salida"),
    pedigree_fam: str = typer.Option(None, "--pedigree-fam",
                                     help=".fam con el pedigrí"),
    proband: str = typer.Option(..., "--proband",
                                help="Sample del probando"),
    affected: str = typer.Option("", "--affected",
                                 help="Samples afectados, coma-separados"),
    filter_by_affected: bool = typer.Option(
        True, "--filter-by-affected/--no-filter-by-affected",
        help="Exigir progenitor afectado en dominante. "
             "Desactivar para penetrancia incompleta.",
    ),
    min_dp: int = typer.Option(10, "--min-dp"),
    min_qual: int = typer.Option(20, "--min-qual"),
) -> None:
    from publicgenomicagent.tools.base import MendelianFilterInput
    from publicgenomicagent.tools.mendelian import mendelian_filter
    from publicgenomicagent.tools.pedigree import load_pedigree_from_fam

    if not pedigree_fam:
        console.print("[red]Falta --pedigree-fam[/red]")
        raise typer.Exit(code=2)

    pedigree = load_pedigree_from_fam(Path(pedigree_fam))

    # Si el usuario pasa --affected, sobreescribir el flag affected
    # en cada IndividualSpec correspondiente.
    if affected:
        affected_list = [s.strip() for s in affected.split(",") if s.strip()]
        for ind in pedigree:
            ind.affected = ind.sample in affected_list

    inp = MendelianFilterInput(
        trio_vcf=Path(vcf),
        output_dir=Path(out),
        pedigree=pedigree,
        proband=proband,
        min_dp=min_dp,
        min_qual=min_qual,
        filter_by_affected=filter_by_affected,
    )

    result = mendelian_filter(inp)
    console.print(f"[green]OK[/green] {result.message}")
    for k, v in result.counts.items():
        console.print(f"  {k}: {v}")


@tool_app.command("plink-validate")
def tool_plink_validate(
    vcf: str = typer.Option(..., "--vcf", "-i",
                            help="VCF del trío"),
    out: str = typer.Option(..., "--out", "-o",
                            help="Directorio de salida"),
    pedigree_fam: str = typer.Option(..., "--pedigree-fam",
                                     help=".fam con el pedigrí"),
    proband: str = typer.Option(..., "--proband",
                                help="Sample del probando"),
) -> None:
    from publicgenomicagent.tools.base import PlinkValidateInput
    from publicgenomicagent.tools.mendelian import plink_validate
    from publicgenomicagent.tools.pedigree import load_pedigree_from_fam

    pedigree = load_pedigree_from_fam(Path(pedigree_fam))
    inp = PlinkValidateInput(
        trio_vcf=Path(vcf),
        output_dir=Path(out),
        pedigree=pedigree,
        proband=proband,
    )
    result = plink_validate(inp)
    console.print(f"[green]OK[/green] {result.message}")
    console.print(f"  mendel: {result.mendel_errors}")
    console.print(f"  ibd:    {result.ibd_report}")


@tool_app.command("extract-hpo")
def tool_extract_hpo(
    text: str = typer.Option(..., "--text", "-t",
                             help="Texto clínico (en inglés)"),
    out: str = typer.Option(..., "--out", "-o",
                            help="Directorio de salida"),
    backend: str = typer.Option("local", "--backend",
                                help="local | openrouter | api | azure | llama_cpp"),
    model: str = typer.Option("mistral_24b", "--model",
                              help="Tipo de modelo (mistral_24b, llama3_70b, ...)"),
    device: str = typer.Option("auto", "--device",
                               help="cuda:0 | cpu | auto"),
    extractor: str = typer.Option("retrieval", "--extractor",
                                  help="simple | iterative | multi | retrieval"),
    skip_verification: bool = typer.Option(
        False, "--skip-verification",
        help="Omitir la fase de verificación (más rápido, menos preciso)",
    ),
    rdma_cache: str = typer.Option(None, "--rdma-cache",
                                   help="Directorio de cache RDMA (default: ~/.pga/cache/rdma)"),
) -> None:
    from publicgenomicagent.tools.base import ExtractHPOInput
    from publicgenomicagent.tools.extract_hpo import extract_hpo

    inp = ExtractHPOInput(
        text=text,
        output_dir=Path(out),
        backend=backend,
        model_type=model,
        device=device,
        extractor_type=extractor,
        skip_verification=skip_verification,
        rdma_cache_dir=Path(rdma_cache) if rdma_cache else None,
    )
    result = extract_hpo(inp)
    console.print(f"[green]OK[/green] {result.message}")
    for k, v in result.counts.items():
        console.print(f"  {k}: {v}")
    console.print(f"  → {result.hpo_terms_json}")


@tool_app.command("phenotype-ranking")
def tool_phenotype_ranking(
    hpo: str = typer.Option(..., "--hpo", "-p",
                            help="HPO IDs separados por coma (HP:0000083,HP:0004322)"),
    out: str = typer.Option(..., "--out", "-o",
                            help="Directorio de salida"),
    negated: str = typer.Option("", "--negated",
                                help="HPO negados, separados por coma"),
    vcf: str = typer.Option(None, "--vcf",
                            help="VCF del paciente (modo genotipo-aware, opcional)"),
    assembly: str = typer.Option("hg38", "--assembly",
                                 help="hg19 | hg38 (solo con VCF)"),
    sex: str = typer.Option("UNKNOWN", "--sex",
                            help="MALE | FEMALE | UNKNOWN"),
    age: str = typer.Option(None, "--age", help="Edad del probando"),
    top_n: int = typer.Option(50, "--top-n", help="Candidatos a incluir en el report"),
    lirical_dir: str = typer.Option(None, "--lirical-dir",
                                    help="Directorio de LIRICAL (default: ~/.pga/cache/lirical)"),
) -> None:
    from publicgenomicagent.tools.base import PhenotypeRankingInput
    from publicgenomicagent.tools.phenotype_ranking import phenotype_ranking

    hpo_ids = [h.strip() for h in hpo.split(",") if h.strip()]
    negated_ids = [h.strip() for h in negated.split(",") if h.strip()]

    inp = PhenotypeRankingInput(
        hpo_ids=hpo_ids,
        negated_hpo_ids=negated_ids,
        output_dir=Path(out),
        vcf=Path(vcf) if vcf else None,
        assembly=assembly,
        sex=sex,
        age=age,
        top_n=top_n,
        lirical_dir=Path(lirical_dir) if lirical_dir else None,
    )
    result = phenotype_ranking(inp)
    console.print(f"[green]OK[/green] {result.message}")
    console.print(f"  TSV: {result.ranking_tsv}")
    console.print(f"  Top 5:")
    for c in result.top_candidates[:5]:
        console.print(
            f"    {c['rank']:>3}  {c['disease_name']}  "
            f"({c['disease_curie']})  post={c['posttest_prob']}"
        )


@tool_app.command("annotate-variants")
def tool_annotate_variants(
    vcf: str = typer.Option(..., "--vcf", "-i", help="VCF de entrada"),
    annotations_vcf: str = typer.Option(
        ..., "--annotations-vcf", "-a",
        help="VCF con anotaciones (ClinVar, gnomAD, cohorte)",
    ),
    out: str = typer.Option(..., "--out", "-o", help="VCF anotado de salida"),
    columns: str = typer.Option(
        "INFO/CLNSIG,INFO/CLNDN,INFO/CLNREVSTAT",
        "--columns",
        help="Columnas a copiar (separadas por coma)",
    ),
    no_rename_chrs: bool = typer.Option(
        False, "--no-rename-chrs",
        help="No normalizar contigs chr1 <-> 1",
    ),
    region: str = typer.Option(None, "--region", "-r", help="Anotar solo un ROI"),
) -> None:
    """Anota un VCF con columnas de un VCF de referencia."""
    from publicgenomicagent.tools.base import AnnotateVariantsInput
    from publicgenomicagent.tools.annotate import annotate_variants

    cols = [c.strip() for c in columns.split(",") if c.strip()]
    inp = AnnotateVariantsInput(
        vcf=Path(vcf),
        annotations_vcf=Path(annotations_vcf),
        output_vcf=Path(out),
        columns=cols,
        rename_chrs=not no_rename_chrs,
        region=region,
    )
    result = annotate_variants(_runtime(), inp)
    console.print(f"[green]OK[/green] {result.message}")
    console.print(f"  VCF: {result.output_vcf}")
    console.print(f"  anotadas: {result.variants_annotated} / {result.variants_total}")


# ----------------------------- phenotype -------------------------------

phenotype_app = typer.Typer(help="Bootstrap de la capa de fenotipo")
app.add_typer(phenotype_app, name="phenotype")


@phenotype_app.command("bootstrap")
def phenotype_bootstrap(
    only_rdma: bool = typer.Option(False, "--only-rdma",
                                   help="Solo descargar vector stores de RDMA"),
    only_lirical: bool = typer.Option(False, "--only-lirical",
                                      help="Solo instalar LIRICAL"),
    with_model: bool = typer.Option(False, "--with-model",
                                    help="Descargar Mistral 24B (~14 GB, requiere GPU)"),
) -> None:
    """Descarga y configura la capa de fenotipo (RDMA + LIRICAL)."""
    import subprocess
    import sys
    from publicgenomicagent.env.paths import repo_root

    script = repo_root() / "scripts" / "phenotype_bootstrap.py"
    if not script.exists():
        console.print(f"[red]Script no encontrado:[/red] {script}")
        raise typer.Exit(code=2)

    args = [sys.executable, str(script)]
    if only_rdma:
        args.append("--only-rdma")
    if only_lirical:
        args.append("--only-lirical")
    if with_model:
        args.append("--with-model")

    result = subprocess.run(args, check=False)
    raise typer.Exit(code=result.returncode)


# ----------------------------- registry --------------------------------

@tool_app.command("list")
def tool_list() -> None:
    """Lista todas las tools registradas en el agente."""
    from publicgenomicagent.tools.registry import TOOL_REGISTRY

    table = Table(title="Tools registradas")
    table.add_column("Nombre")
    table.add_column("Runtime")
    table.add_column("Tags")
    table.add_column("Descripción")
    for name, spec in sorted(TOOL_REGISTRY.items()):
        table.add_row(
            name,
            "[green]sí[/green]" if spec.needs_runtime else "[dim]no[/dim]",
            ", ".join(spec.tags),
            spec.description,
        )
    console.print(table)


@tool_app.command("describe")
def tool_describe(
    name: str = typer.Argument(..., help="Nombre de la tool"),
) -> None:
    """Muestra el esquema Pydantic de una tool."""
    import json
    from publicgenomicagent.tools.registry import describe_tool

    try:
        d = describe_tool(name)
    except KeyError as e:
        console.print(f"[red]{e}[/red]")
        raise typer.Exit(code=2)

    console.print(f"[bold]{d['name']}[/bold] — {d['description']}")
    console.print(f"needs_runtime: {d['needs_runtime']}")
    console.print(f"tags: {', '.join(d['tags'])}")
    console.print("\n[bold]Input schema:[/bold]")
    console.print_json(json.dumps(d["input_schema"]))


# ----------------------------- run -------------------------------------

@app.command("run-trio")
def run_trio(
    father: str = typer.Option(..., "--father", help="BAM del padre"),
    mother: str = typer.Option(..., "--mother", help="BAM de la madre"),
    proband: str = typer.Option(..., "--proband", help="BAM del probando"),
    reference: str = typer.Option(..., "--reference", "-f", help="FASTA de referencia"),
    region: str = typer.Option(..., "--region", "-r", help="chr:start-end"),
    case_id: str = typer.Option("trio", "--case-id"),
    label: str = typer.Option("", "--label", help="Etiqueta del ROI (p.ej. gen)"),
    max_steps: int = typer.Option(50, "--max-steps"),
    planner_kind: str = typer.Option(
        "rule", "--planner", "-p",
        help="rule (determinista) | llm (híbrido, legacy) | decision (determinista + LLM solo en bifurcaciones)",
    ),
    skippable: str = typer.Option(
        "", "--skippable",
        help="Pasos opcionales que el LLM puede saltar con --planner decision "
             "(lista separada por comas, p.ej. prioritize_variants). Vacío = ninguno.",
    ),
    clinvar: str = typer.Option(
        None, "--clinvar",
        help="VCF de ClinVar (opcional). Si se pasa, se anota el VCF final.",
    ),
    hpo_text: str = typer.Option(
        None, "--hpo-text",
        help="Texto clinico para extraer HPO (backend pleio-hpo, CPU)",
    ),
    ped: str = typer.Option(
        None, "--ped",
        help="PED confirmado del caso (FID IID PID MID SEX PHENO). Sustituye "
             "al pedigrí implícito y se valida contra los BAM.",
    ),
    relatedness_sites: str = typer.Option(
        None, "--relatedness-sites",
        help="Panel de SNV comunes (VCF o TSV CHROM POS REF ALT). Activa la "
             "verificación familiar (IBS local) como parte de la puerta de QC.",
    ),
    allow_unverified_relatedness: bool = typer.Option(
        False, "--allow-unverified-relatedness",
        help="Decisión humana: continuar si la verificación familiar resulta "
             "'no verificable' (pocos sitios). Queda registrada en la sesión.",
    ),
    max_af: float = typer.Option(
        None, "--max-af",
        help="Filtro de rareza: descarta variantes con frecuencia gnomAD v4 (global u "
             "Oriente Medio) mayor que este valor, p.ej. 0.01. Anota frecuencias antes.",
    ),
) -> None:
    """Ejecuta el loop agéntico sobre un trío.

    Con --hpo-text, extrae los terminos HPO del texto y prioriza
    enfermedades candidatas (LIRICAL) antes del análisis genómico.

    Con --planner rule (default), usa el RuleBasedPlanner determinista.
    Con --planner llm, usa el LLMPlanner contra el Ollama local; si el
    LLM alucina (tool desconocida, args inválidos, stop prematuro),
    cae automáticamente al RuleBasedPlanner.
    """
    from publicgenomicagent.agent.loop import AgentLoop, build_trio_case
    from publicgenomicagent.agent.state import AgentState, SessionContext
    from publicgenomicagent.tools.base import GenomicRange

    chrom, _, coords = region.partition(":")
    start_s, _, end_s = coords.partition("-")
    roi = GenomicRange(
        chrom=chrom,
        start=int(start_s),
        end=int(end_s),
        label=label,
    )

    case = build_trio_case(
        case_id=case_id,
        father_bam=Path(father),
        mother_bam=Path(mother),
        proband_bam=Path(proband),
        roi=roi,
        reference_fasta=Path(reference),
    )

    if hpo_text:
        case.phenotype_text = {"proband": hpo_text}

    state = AgentState(case=case)
    state.bams = {
        "father": Path(father),
        "mother": Path(mother),
        "proband": Path(proband),
    }
    state.references["hg38"] = Path(reference)

    if clinvar:
        clinvar_path = Path(clinvar)
        if not clinvar_path.exists():
            console.print(f"[red]ClinVar no existe:[/red] {clinvar_path}")
            raise typer.Exit(code=2)
        state.references["clinvar"] = clinvar_path
        console.print(f"[dim]ClinVar configurado: {clinvar_path.name}[/dim]")

    _apply_family_options(state, ped, relatedness_sites, allow_unverified_relatedness, max_af)
    ctx = SessionContext(state=state, runtime=_runtime())
    from publicgenomicagent.agent.planner import (
        RuleBasedPlanner,
        RuleFirstLLMPlanner,
    )

    planner = None
    if planner_kind == "llm":
        # El flag "llm" usa el planner híbrido RuleFirstLLMPlanner:
        # reglas primero, LLM como desambiguador. El LLMPlanner puro
        # (LLM-first con fallback) sigue disponible en el módulo para
        # tests y usos programáticos.
        from publicgenomicagent.agent.config import load_config
        from publicgenomicagent.agent.llm_factory import build_llm_client

        cfg = load_config().llm
        console.print(
            f"[dim]planner=llm (hybrid) provider={cfg.provider} "
            f"model={cfg.model} include_paths={cfg.include_paths}[/dim]"
        )
        client = build_llm_client(cfg)
        planner = RuleFirstLLMPlanner(
            client=client,
            rule=RuleBasedPlanner(),
            include_paths=cfg.include_paths,
        )
    elif planner_kind == "rule":
        planner = RuleBasedPlanner()
    elif planner_kind == "decision":
        from publicgenomicagent.agent.config import load_config
        from publicgenomicagent.agent.decision_planner import (
            DecisionPlanner, build_chooser, parse_skippable,
        )

        cfg = load_config().llm
        planner = DecisionPlanner(
            chooser=build_chooser(cfg),
            skippable=parse_skippable(skippable),
        )
        console.print(
            f"[dim]planner=decision (determinista; LLM solo en bifurcaciones) "
            f"model={cfg.model}[/dim]"
        )
    else:
        console.print(
            f"[red]--planner debe ser 'rule', 'llm' o 'decision', no '{planner_kind}'[/red]"
        )
        raise typer.Exit(code=2)

    loop = AgentLoop(max_steps=max_steps, planner=planner)
    results = loop.run(ctx)

    console.print(f"[bold]Loop terminado:[/bold] {len(results)} iteraciones")
    for r in results:
        if r.executed:
            console.print(f"  [green]✓[/green] {r.step_name} → {r.tool_name}")
        else:
            console.print(f"  [yellow]·[/yellow] {r.step_name}: {r.skipped_reason}")

    console.print("\n[bold]Notas:[/bold]")
    for n in state.notes:
        console.print(f"  - {n}")

    out_json = Path("results") / f"{case_id}.session.json"
    state.to_json(out_json)
    console.print(f"\n[green]Estado guardado:[/green] {out_json}")


@app.command("run-family")
def run_family(
    ped: str = typer.Option(None, "--ped", help="PED confirmado de la familia (FID IID PID MID SEX PHENO)"),
    family: str = typer.Option(None, "--family",
                               help="Tabla familiar aprobada (pga family approve); alternativa a --ped. "
                                    "Los BAM y el probando se toman de la tabla si no se dan."),
    bam: list[str] = typer.Option(
        None, "--bam",
        help="BAM de un individuo del PED como ID=ruta. Repetible: --bam P1=p1.bam --bam P2=p2.bam",
    ),
    reference: str = typer.Option(..., "--reference", "-f", help="FASTA de referencia"),
    region: str = typer.Option(..., "--region", "-r", help="chr:start-end"),
    proband: str = typer.Option(None, "--proband", help="ID del probando (por defecto: único afectado)"),
    case_id: str = typer.Option("family", "--case-id"),
    label: str = typer.Option("", "--label", help="Etiqueta del ROI (p.ej. gen)"),
    max_steps: int = typer.Option(80, "--max-steps"),
    planner_kind: str = typer.Option(
        "decision", "--planner", "-p", help="rule | decision (por defecto) | llm (legacy)",
    ),
    clinvar: str = typer.Option(None, "--clinvar", help="VCF de ClinVar (opcional)"),
    relatedness_sites: str = typer.Option(
        None, "--relatedness-sites",
        help="Panel de SNV comunes: activa la verificación familiar en la puerta de QC.",
    ),
    allow_unverified_relatedness: bool = typer.Option(
        False, "--allow-unverified-relatedness",
        help="Decisión humana registrada: continuar si la verificación familiar es 'no verificable'.",
    ),
    max_af: float = typer.Option(
        None, "--max-af",
        help="Filtro de rareza: descarta variantes con frecuencia gnomAD v4 (global u "
             "Oriente Medio) mayor que este valor, p.ej. 0.01. Anota frecuencias antes.",
    ),
    hpo: str = typer.Option(
        None, "--hpo",
        help="Fenotipo del probando: HPO separados por coma (p.ej. HP:0000090,HP:0000083). "
             "Activa LIRICAL y el cruce fenotipo × genotipo en el informe.",
    ),
) -> None:
    """Analiza una familia de cualquier tamaño a partir de un PED y un BAM por individuo.

    El PED puede incluir individuos sin BAM (p.ej. los abuelos que cierran un
    bucle de consanguinidad): cuentan para el parentesco y la segregación.
    """
    from publicgenomicagent.agent.loop import AgentLoop
    from publicgenomicagent.agent.planner import RuleBasedPlanner
    from publicgenomicagent.agent.state import AgentState, SessionContext
    from publicgenomicagent.tools.base import CaseManifest, GenomicRange

    if bool(ped) == bool(family):
        console.print("[red]Indique --ped o --family (uno de los dos)[/red]")
        raise typer.Exit(code=2)
    family_rec = None
    if family:
        from publicgenomicagent.tools.family_table import check_approval, load_family_table, ped_path
        try:
            family_rec = check_approval(Path(family))
        except ValueError as e:
            console.print(f"[red]{e}[/red]")
            raise typer.Exit(code=2)
        ft = load_family_table(Path(family))
        ped = str(ped_path(Path(family).expanduser().resolve()))
        proband = proband or ft.proband
        if not bam:
            bam = [f"{k}={v}" for k, v in ft.bams.items()]
    if not bam:
        console.print("[red]Faltan los BAM (--bam ID=ruta, o columna bam en la tabla)[/red]")
        raise typer.Exit(code=2)
    bams: dict[str, Path] = {}
    for item in bam:
        sid, sep, path = item.partition("=")
        if not sep or not sid or not path:
            console.print(f"[red]--bam debe ser ID=ruta, no '{item}'[/red]")
            raise typer.Exit(code=2)
        bp = Path(path).expanduser().resolve()
        if not bp.exists():
            console.print(f"[red]BAM no existe:[/red] {bp}")
            raise typer.Exit(code=2)
        if sid in bams:
            console.print(f"[red]BAM duplicado para {sid}[/red]")
            raise typer.Exit(code=2)
        bams[sid] = bp

    chrom, _, coords = region.partition(":")
    start_s, _, end_s = coords.partition("-")
    roi = GenomicRange(chrom=chrom, start=int(start_s), end=int(end_s), label=label)
    case = CaseManifest(case_id=case_id, source="clinical", candidate_rois=[roi], proband=proband)
    state = AgentState(case=case)
    state.bams = bams
    state.references["hg38"] = Path(reference).expanduser().resolve()
    if clinvar:
        cv = Path(clinvar).expanduser().resolve()
        if not cv.exists():
            console.print(f"[red]ClinVar no existe:[/red] {cv}")
            raise typer.Exit(code=2)
        state.references["clinvar"] = cv

    if proband and proband not in bams:
        console.print(f"[red]El probando {proband} no tiene BAM (--bam {proband}=...)[/red]")
        raise typer.Exit(code=2)
    _apply_family_options(state, ped, relatedness_sites, allow_unverified_relatedness, max_af)
    if family_rec:
        state.note(f"pedigrí desde tabla familiar aprobada por {family_rec['approved_by']} "
                   f"({family_rec['approved_at']}; tabla sha256 {family_rec['table_sha256'][:12]})")
        state.params["family_approval"] = family_rec
    if state.case.proband not in bams:
        console.print(f"[red]El probando {state.case.proband} no tiene BAM[/red]")
        raise typer.Exit(code=2)
    if hpo:
        ids = [h.strip() for h in hpo.split(",") if h.strip()]
        bad = [h for h in ids if not re.fullmatch(r"HP:\d{7}", h)]
        if bad:
            console.print(f"[red]--hpo: términos no válidos {bad} (formato HP:0000000)[/red]")
            raise typer.Exit(code=2)
        state.case.hpo_terms[state.case.proband] = ids
        state.note(f"fenotipo del probando: {len(ids)} términos HPO")

    if planner_kind == "rule":
        planner = RuleBasedPlanner()
    elif planner_kind == "decision":
        from publicgenomicagent.agent.config import load_config
        from publicgenomicagent.agent.decision_planner import DecisionPlanner, build_chooser

        planner = DecisionPlanner(chooser=build_chooser(load_config().llm))
    elif planner_kind == "llm":
        from publicgenomicagent.agent.config import load_config
        from publicgenomicagent.agent.llm_factory import build_llm_client
        from publicgenomicagent.agent.planner import RuleFirstLLMPlanner

        cfg = load_config().llm
        planner = RuleFirstLLMPlanner(client=build_llm_client(cfg), rule=RuleBasedPlanner(),
                                      include_paths=cfg.include_paths)
    else:
        console.print("[red]--planner debe ser rule, decision o llm[/red]")
        raise typer.Exit(code=2)

    seq = [i.sample for i in state.case.pedigree if i.sample in bams]
    unseq = [i.sample for i in state.case.pedigree if i.sample not in bams]
    console.print(f"[bold]Familia {case_id}[/bold]: probando {state.case.proband}; "
                  f"secuenciados {seq}; sin BAM {unseq or '—'}")

    ctx = SessionContext(state=state, runtime=_runtime())
    results = AgentLoop(max_steps=max_steps, planner=planner).run(ctx)
    console.print(f"[bold]Loop terminado:[/bold] {len(results)} iteraciones")
    for r in results:
        if r.executed:
            console.print(f"  [green]✓[/green] {r.step_name} → {r.tool_name}")
        else:
            console.print(f"  [yellow]·[/yellow] {r.step_name}: {r.skipped_reason}")
    mf = state.latest("mendelian_filter")
    if mf:
        console.print(f"[bold]Segregación:[/bold] {mf.get('message', '')}")
    console.print("\n[bold]Notas:[/bold]")
    for n in state.notes:
        console.print(f"  - {n}")
    out_json = Path("results") / f"{case_id}.session.json"
    state.to_json(out_json)
    console.print(f"\n[green]Estado guardado:[/green] {out_json}")


# ----------------------------- llm -------------------------------------

family_app = typer.Typer(help="Tabla familiar para clínicos: plantilla, revisión con dibujo y aprobación")
app.add_typer(family_app, name="family")


@family_app.command("template")
def family_template(
    out: str = typer.Option("family.tsv", "--out", "-o", help="Fichero de la plantilla (TSV)"),
    lang: str = typer.Option("en", "--lang", help="en | es"),
) -> None:
    """Escribe una tabla familiar de ejemplo para rellenar (se abre en Excel o LibreOffice)."""
    from publicgenomicagent.tools.family_table import TEMPLATE_EN, TEMPLATE_ES
    p = Path(out)
    if p.exists():
        console.print(f"[red]Ya existe {p}; no lo sobrescribo[/red]")
        raise typer.Exit(code=2)
    p.write_text(TEMPLATE_ES if lang == "es" else TEMPLATE_EN, encoding="utf-8")
    console.print(f"Plantilla escrita: {p}. Rellénela y revísela con: pga family check {p}")


@family_app.command("check")
def family_check(
    table: str = typer.Argument(..., help="Tabla familiar (TSV/CSV)"),
    html: str = typer.Option(None, "--html", help="Página de revisión (por defecto <tabla>.check.html)"),
) -> None:
    """Interpreta la tabla, dibuja el pedigrí y genera la página de revisión para el clínico."""
    from publicgenomicagent.tools.family_table import check_page, load_family_table, summary
    from publicgenomicagent.tools.pedigree_plot import draw_pedigree
    t = Path(table).expanduser().resolve()
    try:
        ft = load_family_table(t)
    except ValueError as e:
        console.print(f"[red]{e}[/red]")
        raise typer.Exit(code=2)
    console.print(summary(ft), markup=False, highlight=False)
    svg = None
    if ft.ok:
        try:
            svg = draw_pedigree(ft, t.with_name(t.stem + ".pedigree.svg")).read_text()
        except Exception as e:  # noqa: BLE001
            console.print(f"[yellow]Sin dibujo: {e}[/yellow]")
    page = Path(html) if html else t.with_name(t.stem + ".check.html")
    page.write_text(check_page(ft, svg, t.name), encoding="utf-8")
    if ft.ok:
        from publicgenomicagent.tools.family_table import record_review
        record_review(t, drawing=svg is not None)
    console.print(f"Página de revisión: {page}")
    if not ft.ok:
        raise typer.Exit(code=2)


@family_app.command("approve")
def family_approve(
    table: str = typer.Argument(..., help="Tabla familiar revisada"),
    by: str = typer.Option(..., "--by", help="Quién aprueba (queda registrado)"),
) -> None:
    """Aprueba la tabla: escribe el PED y el registro de aprobación con los hashes."""
    from publicgenomicagent.tools.family_table import approve
    try:
        rec = approve(Path(table), by=by)
    except ValueError as e:
        console.print(f"[red]{e}[/red]")
        raise typer.Exit(code=2)
    console.print(f"Aprobada por {rec['approved_by']} ({rec['approved_at']}). PED: {rec['ped']}")


knowledge_app = typer.Typer(help="Datos de referencia que se descargan una vez")
app.add_typer(knowledge_app, name="knowledge")


@knowledge_app.command("fetch-hpo-genes")
def knowledge_fetch_hpo_genes() -> None:
    """Descarga genes_to_disease.txt de la HPO (relación enfermedad -> gen para el cruce
    fenotipo × genotipo). Una vez; después funciona sin red."""
    from publicgenomicagent.knowledge.disease_genes import fetch_hpo_genes
    p = fetch_hpo_genes()
    n = sum(1 for _ in p.open()) - 1
    console.print(f"HPO genes_to_disease: {n} asociaciones en {p}")


casebook_app = typer.Typer(help="Libro de casos sintéticos con respuesta conocida")
app.add_typer(casebook_app, name="casebook")


@casebook_app.command("run")
def casebook_run(
    cases: list[str] = typer.Argument(None, help="Casos a ejecutar (id o carpeta). Vacío = todos"),
    cases_dir: str = typer.Option("casebook/cases", "--cases-dir", help="Carpeta de los casos"),
    workdir: str = typer.Option("~/pga_casebook", "--workdir", help="Directorio de trabajo"),
    offline: str = typer.Option(None, "--offline-data",
                                help="Datos sin red: <dir>/<caso>/seq.fa y gnomad.json (para pruebas)"),
    no_phenotype: bool = typer.Option(False, "--no-phenotype", help="No ejecutar LIRICAL"),
) -> None:
    """Construye, ejecuta y puntúa los casos, y escribe el índice casebook.html."""
    import json as _json
    from publicgenomicagent.casebook.build import build_case
    from publicgenomicagent.casebook.index import render_index
    from publicgenomicagent.casebook.run import run_case, score
    from publicgenomicagent.tools.family_table import load_family_table
    root = Path(cases_dir).expanduser().resolve()
    dirs = sorted(d for d in root.iterdir() if (d / "case.yaml").exists())
    if cases:
        dirs = [d for d in dirs if d.name in cases or str(d) in cases]
    if not dirs:
        console.print("[red]No hay casos que ejecutar[/red]")
        raise typer.Exit(code=2)
    work_root = Path(workdir).expanduser().resolve()
    cards, stories, drawings, reports = [], {}, {}, {}
    for d in dirs:
        off = Path(offline) / d.name if offline else None
        try:
            built = build_case(d, work_root / d.name,
                               seq_fasta=off / "seq.fa" if off else None,
                               gnomad_json=off / "gnomad.json" if off else None,
                               log=lambda m: console.print(m, markup=False, highlight=False))
        except Exception as e:  # noqa: BLE001
            import yaml as _yaml
            spec = _yaml.safe_load((d / "case.yaml").read_text())
            card = {"case": spec["id"], "title": spec["title"], "gene": spec["gene"],
                    "inheritance": spec["inheritance"], "scenario": spec["scenario"],
                    "tests": spec.get("tests", ""), "passed": False, "n_sites": 0, "n_panel_sites": 0,
                    "checks": [{"check": "Case data built", "expected": "yes",
                                "observed": f"{type(e).__name__}: {str(e)[:300]}", "ok": False}]}
            cards.append(card)
            stories[card["case"]] = (d / "story.md").read_text()
            console.print(f"{card['case']}: [red]no se pudo construir[/red]: {e}")
            continue
        ran = run_case(built, phenotype=not no_phenotype)
        card = score(built["spec"], built["truth"], ran)
        (built["work"] / "scorecard.json").write_text(_json.dumps(card, indent=1, default=str))
        cards.append(card)
        stories[card["case"]] = (d / "story.md").read_text()
        if ran.get("report"):
            reports[card["case"]] = f"{d.name}/report.html"
        try:
            from publicgenomicagent.tools.pedigree_plot import draw_pedigree
            svg = draw_pedigree(load_family_table(built["table"]), built["work"] / "pedigree.svg",
                                title=card["title"])
            drawings[card["case"]] = svg.read_text()
        except Exception:  # noqa: BLE001
            pass
        mark = "[green]as expected[/green]" if card["passed"] else "[red]NOT as expected[/red]"
        console.print(f"{card['case']}: {mark}")
        for r in card["checks"]:
            console.print(f"   {'✓' if r['ok'] else ('–' if r['ok'] is None else '✗')} {r['check']}: expected {r['expected']}, "
                          f"observed {r['observed']}", markup=False, highlight=False)
    out = render_index(cards, work_root / "casebook.html", stories, drawings, reports)
    console.print(f"Índice: {out}  ({sum(c['passed'] for c in cards)}/{len(cards)} como se esperaba)")


llm_app = typer.Typer(help="Cliente LLM local (Ollama / llama.cpp)")
app.add_typer(llm_app, name="llm")


@llm_app.command("ping")
def llm_ping(
    model: str = typer.Option(None, "--model", help="Override del modelo"),
    endpoint: str = typer.Option(None, "--endpoint", help="Override del endpoint"),
) -> None:
    """Hace un complete trivial al LLM configurado."""
    import time
    from publicgenomicagent.agent.config import load_config
    from publicgenomicagent.agent.llm_factory import build_llm_client

    cfg = load_config().llm
    if model:
        cfg.model = model
    if endpoint:
        cfg.endpoint = endpoint

    console.print(f"[dim]provider={cfg.provider} model={cfg.model}[/dim]")
    console.print(f"[dim]endpoint={cfg.endpoint}[/dim]")

    client = build_llm_client(cfg)
    t0 = time.perf_counter()
    try:
        out = client.complete("Responde solo 'pong'.", "ping")
    except Exception as e:  # noqa: BLE001
        console.print(f"[red]ERROR[/red] {type(e).__name__}: {e}")
        raise typer.Exit(code=1)
    dt = time.perf_counter() - t0

    console.print(f"[green]OK[/green] en {dt:.2f}s")
    console.print(f"respuesta: {out[:200]}")


@app.command("plan")
def plan(
    session_json: str = typer.Argument(..., help="Estado de sesión guardado"),
    include_paths: bool = typer.Option(
        False, "--include-paths",
        help="Enviar rutas absolutas al LLM (privacidad: por defecto no)",
    ),
    dry_run: bool = typer.Option(
        False, "--dry-run",
        help="Solo construir el prompt, no llamar al LLM",
    ),
) -> None:
    """Carga un session.json y pide al LLMPlanner la siguiente acción."""
    import json as _json
    from publicgenomicagent.agent.config import load_config
    from publicgenomicagent.agent.llm_factory import build_llm_client
    from publicgenomicagent.agent.planner import LLMPlanner
    from publicgenomicagent.agent.prompts import render_user_prompt
    from publicgenomicagent.agent.state import AgentState

    p = Path(session_json)
    if not p.exists():
        console.print(f"[red]No existe:[/red] {p}")
        raise typer.Exit(code=2)

    state = AgentState.model_validate_json(p.read_text())

    if dry_run:
        console.print(render_user_prompt(state, include_paths=include_paths))
        raise typer.Exit(code=0)

    cfg = load_config().llm
    client = build_llm_client(cfg)
    planner = LLMPlanner(client=client, include_paths=include_paths)
    action = planner.next_action(state)

    console.print("[bold]Acción propuesta:[/bold]")
    if action is None:
        console.print("  (stop)")
    else:
        console.print(f"  tool: {action.tool_name}")
        console.print(f"  args: {action.args}")
        console.print(f"  rationale: {action.rationale}")

    console.print("\n[bold]Notas del planner:[/bold]")
    for n in state.notes:
        console.print(f"  - {n}")

# ----------------------------- report ----------------------------------

@app.command("report")
def report(
    session_json: str = typer.Argument(..., help="Estado de sesión guardado"),
    out: str = typer.Option(
        "report.html", "--out", "-o",
        help="Fichero HTML de salida",
    ),
    viewer: str = typer.Option(
        "jbrowse", "--viewer",
        help="jbrowse (visor embebido sin red) | none (solo tablas y enlaces IGV)",
    ),
    no_reads: bool = typer.Option(
        False, "--no-reads",
        help="No incrustar lecturas (BAM) en el visor: solo genotipos y referencia",
    ),
    redact_paths: bool = typer.Option(
        False, "--redact-paths",
        help="Sustituir rutas absolutas por el nombre del fichero (para compartir el informe)",
    ),
) -> None:
    """Genera un informe HTML autocontenido a partir de un session.json."""
    from publicgenomicagent.agent.report import render_session_report

    src_path = Path(session_json)
    if not src_path.exists():
        console.print(f"[red]No existe:[/red] {src_path}")
        raise typer.Exit(code=2)

    try:
        if viewer not in ("jbrowse", "none"):
            console.print("[red]--viewer debe ser jbrowse o none[/red]")
            raise typer.Exit(code=2)
        out_path = render_session_report(src_path, Path(out), viewer=viewer,
                                         include_reads=not no_reads,
                                         redact_paths=redact_paths)
    except Exception as e:  # noqa: BLE001
        console.print(f"[red]ERROR[/red] {type(e).__name__}: {e}")
        raise typer.Exit(code=1)

    console.print(f"[green]Informe generado:[/green] {out_path}")
    console.print(f"[dim]Ábrelo con: xdg-open {out_path}[/dim]")

# ----------------------------- igv -------------------------------------

@app.command("igv")
def igv(
    session_json: str = typer.Argument(..., help="Estado de sesión guardado"),
    out: str = typer.Option(
        None, "--out", "-o",
        help="Fichero session.xml de salida (por defecto: <case_id>.igv.xml)",
    ),
    all_tracks: bool = typer.Option(
        False, "--all-tracks",
        help="Incluir TODOS los BAMs/VCFs (por defecto, solo los relevantes)",
    ),
) -> None:
    """Genera un session.xml de IGV y URLs de control para el estado."""
    from publicgenomicagent.agent.igv import build_session_from_state

    src_path = Path(session_json)
    if not src_path.exists():
        console.print(f"[red]No existe:[/red] {src_path}")
        raise typer.Exit(code=2)

    info = build_session_from_state(src_path, all_tracks=all_tracks)

    # Escribir el XML
    if out is None:
        case_id = src_path.stem.replace(".session", "")
        out_path = src_path.parent / f"{case_id}.igv.xml"
    else:
        out_path = Path(out)
    out_path.write_text(info["xml"], encoding="utf-8")

    console.print(f"[green]session.xml generado:[/green] {out_path}")
    console.print(f"[dim]Ábrelo con IGV Desktop: File > Open Session[/dim]")
    console.print()
    console.print(f"[bold]Locus:[/bold] {info['locus'] or '(no definido)'}")
    console.print(f"[bold]Tracks:[/bold] {len(info['tracks'])}")
    for name, path in info["tracks"]:
        console.print(f"  - {name}  [dim]{path}[/dim]")
    console.print()
    console.print("[bold]Control URLs (IGV Desktop en localhost:60151):[/bold]")
    console.print(f"  [green]goto[/green]  {info['goto_url']}")
    for t in info["track_urls"]:
        console.print(f"  [green]load[/green]  {t['url']}")
    console.print()
    console.print(
        "[dim]Nota: las URLs de control solo funcionan si IGV Desktop "
        "está abierto en el puerto 60151 (por defecto).[/dim]"
    )

# ----------------------------- sandbox ---------------------------------

sandbox_app = typer.Typer(help="Consumir catalogos del proyecto Sandbox")
app.add_typer(sandbox_app, name="sandbox")


@sandbox_app.command("list")
def sandbox_list(
    root: str = typer.Argument(..., help="Directorio raiz del Sandbox"),
) -> None:
    """Lista los casos disponibles en un Sandbox."""
    from publicgenomicagent.agent.sandbox import SandboxCatalog, SandboxError

    try:
        catalog = SandboxCatalog(Path(root))
        cases = catalog.list_cases()
    except SandboxError as e:
        console.print(f"[red]Error:[/red] {e}")
        raise typer.Exit(code=2)

    table = Table(title=f"Sandbox: {len(cases)} casos")
    table.add_column("Gene")
    table.add_column("SPDI")
    table.add_column("Zygosity (proband)")
    table.add_column("BAMs")
    table.add_column("HPO")
    for c in cases:
        zyg = c.zygosity.get("proband", "-")
        bams_ok = "[green]3[/green]" if len(c.bams) == 3 else f"[yellow]{len(c.bams)}[/yellow]"
        hpo = f"{len(c.hpo_expected)} terms" if c.hpo_expected else "[dim]-[/dim]"
        table.add_row(c.gene, c.spdi, zyg, bams_ok, hpo)
    console.print(table)

@sandbox_app.command("describe")
def sandbox_describe(
    case_path: str = typer.Argument(..., help="Ruta al caso Sandbox"),
) -> None:
    """Muestra los detalles de un caso Sandbox."""
    import yaml
    from publicgenomicagent.agent.sandbox import SandboxCase

    p = Path(case_path).expanduser().resolve()
    manifest = p / "manifest.yaml"
    if not manifest.exists():
        console.print(f"[red]No es un caso Sandbox:[/red] {p}")
        raise typer.Exit(code=2)

    data = yaml.safe_load(manifest.read_text(encoding="utf-8"))
    gene = data.get("gene", p.parent.name)
    spdi = data.get("spdi", "")
    gt = data.get("ground_truth", {}) or {}
    bams = {}
    bams_dir = p / "bams"
    if bams_dir.exists():
        for s in ("father", "mother", "proband"):
            b = bams_dir / f"{s}.bam"
            if b.exists():
                bams[s] = b

    case = SandboxCase(
        case_id=f"{gene}:{spdi}",
        gene=gene,
        spdi=spdi,
        title=data.get("title", ""),
        clinical_text=data.get("clinical_text", ""),
        chrom=gt.get("chrom", ""),
        zygosity=gt.get("zygosity", {}) or {},
        hpo_expected=data.get("hpo_expected", []) or [],
        path=p,
        bams=bams,
    )

    console.print(f"[bold]{case.gene}[/bold] -- {case.title}")
    console.print(f"  case_id:   {case.case_id}")
    console.print(f"  SPDI:      {case.spdi}")
    console.print(f"  Chrom:     {case.chrom}")
    console.print(f"  Zygosity:  {case.zygosity}")
    console.print(f"  Expected genotypes: {case.expected_genotypes()}")
    console.print(f"  BAMs:      {list(case.bams.keys())}")
    console.print(f"  HPO:       {[h.get('code') for h in case.hpo_expected]}")
    console.print(f"  Clinical:  {case.clinical_text}")

@sandbox_app.command("run")
def sandbox_run(
    case_path: str = typer.Argument(..., help="Ruta al caso Sandbox"),
    reference: str = typer.Option(
        None, "--reference", "-f",
        help="FASTA de referencia (obligatorio si el caso no la incluye)",
    ),
    planner_kind: str = typer.Option(
        "rule", "--planner", "-p",
        help="rule | llm (híbrido, legacy) | decision (determinista + LLM solo en bifurcaciones)",
    ),
    skippable: str = typer.Option(
        "", "--skippable",
        help="Pasos opcionales que el LLM puede saltar con --planner decision "
             "(lista separada por comas, p.ej. prioritize_variants). Vacío = ninguno.",
    ),
    clinvar: str = typer.Option(
        None, "--clinvar",
        help="VCF de ClinVar (opcional)",
    ),
    hpo_text: str = typer.Option(
        None, "--hpo-text",
        help="Texto clinico para extraer HPO (backend pleio-hpo, CPU)",
    ),
    ped: str = typer.Option(
        None, "--ped",
        help="PED confirmado del caso (FID IID PID MID SEX PHENO). Sustituye "
             "al pedigrí implícito y se valida contra los BAM.",
    ),
    relatedness_sites: str = typer.Option(
        None, "--relatedness-sites",
        help="Panel de SNV comunes (VCF o TSV CHROM POS REF ALT). Activa la "
             "verificación familiar (IBS local) como parte de la puerta de QC.",
    ),
    allow_unverified_relatedness: bool = typer.Option(
        False, "--allow-unverified-relatedness",
        help="Decisión humana: continuar si la verificación familiar resulta "
             "'no verificable' (pocos sitios). Queda registrada en la sesión.",
    ),
    max_af: float = typer.Option(
        None, "--max-af",
        help="Filtro de rareza: descarta variantes con frecuencia gnomAD v4 (global u "
             "Oriente Medio) mayor que este valor, p.ej. 0.01. Anota frecuencias antes.",
    ),
    max_steps: int = typer.Option(20, "--max-steps"),
) -> None:
    """Ejecuta el pipeline de PGA sobre un caso Sandbox."""
    import yaml
    from publicgenomicagent.agent.loop import AgentLoop
    from publicgenomicagent.agent.planner import (
        RuleBasedPlanner, RuleFirstLLMPlanner,
    )
    from publicgenomicagent.agent.sandbox import SandboxCase
    from publicgenomicagent.agent.state import AgentState, SessionContext
    from publicgenomicagent.tools.base import (
        CaseManifest, GenomicRange, IndividualSpec,
    )

    p = Path(case_path).expanduser().resolve()
    manifest = p / "manifest.yaml"
    if not manifest.exists():
        console.print(f"[red]No es un caso Sandbox:[/red] {p}")
        raise typer.Exit(code=2)

    # Reference: case-local ref.fa or --reference
    ref_path: Path | None = None
    case_ref = p / "ref.fa"
    if case_ref.exists():
        ref_path = case_ref
    elif reference:
        ref_path = Path(reference).expanduser().resolve()
    if ref_path is None or not ref_path.exists():
        console.print(
            "[red]Falta --reference[/red] (el contrato Sandbox no incluye ref.fa)"
        )
        raise typer.Exit(code=2)

    # Load manifest
    data = yaml.safe_load(manifest.read_text(encoding="utf-8"))
    gene = data.get("gene", p.parent.name)
    spdi = data.get("spdi", "")
    gt = data.get("ground_truth", {}) or {}
    chrom = gt.get("chrom", "")
    zygosity = gt.get("zygosity", {}) or {}

    bams: dict[str, Path] = {}
    bams_dir = p / "bams"
    for s in ("father", "mother", "proband"):
        b = bams_dir / f"{s}.bam"
        if b.exists():
            bams[s] = b

    # Build CaseManifest directly
    pedigree: list[IndividualSpec] = []
    if "father" in bams and "mother" in bams:
        pedigree.append(IndividualSpec(sample="father", sex="M", affected=False))
        pedigree.append(IndividualSpec(sample="mother", sex="F", affected=False))
        proband_affected = zygosity.get("proband") in ("HOM_DEL", "HOM_ALT")
        pedigree.append(IndividualSpec(
            sample="proband", sex="U", affected=proband_affected,
            father="father", mother="mother",
        ))
        proband = "proband"
    else:
        sample = next(iter(bams), "proband")
        pedigree.append(IndividualSpec(sample=sample, sex="U", affected=True))
        proband = sample
        proband_affected = True

    rois: list[GenomicRange] = []
    if chrom and spdi:
        try:
            from publicgenomicagent.agent.sandbox import _parse_spdi
            _refseq, pos, del_len, ins = _parse_spdi(spdi)
            padding = 5000
            start = max(1, pos - padding)
            end = pos + max(del_len, len(ins)) + padding
            rois.append(GenomicRange(chrom=chrom, start=start, end=end, label=gene))
        except Exception:
            pass

    # HPO: del manifest de Sandbox o del --hpo-text
    hpo_terms_pre = {}
    if data.get("hpo_expected"):
        hpo_terms_pre[proband] = [h.get("code") for h in data["hpo_expected"] if h.get("code")]

    phenotype_text_pre = {}
    if hpo_text:
        phenotype_text_pre[proband] = hpo_text

    case_manifest = CaseManifest(
        case_id=f"{gene}_{spdi.replace(':', '_')}",
        source="clinical",
        pedigree=pedigree,
        proband=proband,
        affected_samples=[proband] if proband_affected else [],
        candidate_rois=rois,
        hpo_terms=hpo_terms_pre,
        phenotype_text=phenotype_text_pre,
        candidate_genes=[gene],
        consanguinity=False,
        confidence=1.0,
        extractor="sandbox",
    )

    # State
    state = AgentState(case=case_manifest)
    state.bams = bams
    state.references["hg38"] = ref_path
    if clinvar:
        cv = Path(clinvar).expanduser().resolve()
        if not cv.exists():
            console.print(f"[red]ClinVar no existe:[/red] {cv}")
            raise typer.Exit(code=2)
        state.references["clinvar"] = cv

    # Planner
    if planner_kind == "rule":
        planner = RuleBasedPlanner()
    elif planner_kind == "llm":
        from publicgenomicagent.agent.config import load_config
        from publicgenomicagent.agent.llm_factory import build_llm_client
        cfg = load_config().llm
        planner = RuleFirstLLMPlanner(
            client=build_llm_client(cfg),
            rule=RuleBasedPlanner(),
            include_paths=cfg.include_paths,
        )
    elif planner_kind == "decision":
        from publicgenomicagent.agent.config import load_config
        from publicgenomicagent.agent.decision_planner import (
            DecisionPlanner, build_chooser, parse_skippable,
        )
        planner = DecisionPlanner(
            chooser=build_chooser(load_config().llm),
            skippable=parse_skippable(skippable),
        )
    else:
        console.print("[red]--planner debe ser rule, llm o decision[/red]")
        raise typer.Exit(code=2)

    _apply_family_options(state, ped, relatedness_sites, allow_unverified_relatedness, max_af)
    ctx = SessionContext(state=state, runtime=_runtime())
    loop = AgentLoop(max_steps=max_steps, planner=planner)
    results = loop.run(ctx)

    console.print(f"[bold]{gene}[/bold] ({spdi})")
    console.print(f"Loop: {len(results)} iteraciones")
    for r in results:
        if r.executed:
            console.print(f"  [green]OK[/green] {r.tool_name}")
        else:
            console.print(f"  [yellow].[/yellow] {r.step_name}: {r.skipped_reason}")

    out_json = Path("results") / f"{case_manifest.case_id}.session.json"
    state.to_json(out_json)
    console.print()
    console.print(f"[green]Estado:[/green] {out_json}")



@app.command("chat")
def chat_cmd(
    case: Path | None = typer.Option(
        None, "--case", "-c", help="Manifest del caso (JSON). Sin esto, modo adhoc."
    ),
    llm: bool = typer.Option(
        False, "--llm", help="Usar LLMPlanner (Ollama local) en vez de reglas."
    ),
    verbose: bool = typer.Option(
        False, "--verbose", "-v", help="Mostrar args de tools y notas del loop."
    ),
) -> None:
    """REPL conversacional sobre el loop agéntico."""
    from publicgenomicagent.ui.chat import run_chat

    raise SystemExit(
        run_chat(case_path=case, use_llm=llm, verbose=verbose)
    )


@app.command("audit")
def audit_cmd(
    session: Path = typer.Argument(..., help="Ruta al session.json a auditar"),
    json_output: bool = typer.Option(
        False, "--json", help="Emitir el informe como JSON (no humano)."
    ),
    verify: bool = typer.Option(
        False, "--verify", help="Validar integridad (exit 1 si hay problemas)."
    ),
    verbose: bool = typer.Option(
        False, "--verbose", "-v", help="Incluir args completos y outputs."
    ),
) -> None:
    """Audita un session.json: tools, notas y (opcional) integridad."""
    import json as _json

    from rich.console import Console

    from publicgenomicagent.audit import (
        load_session,
        render_human,
        to_dict,
        verify_session,
    )

    try:
        sess = load_session(session)
    except (FileNotFoundError, ValueError) as e:
        typer.echo(f"error: {e}", err=True)
        raise typer.Exit(code=2)

    if json_output:
        payload = to_dict(sess)
        if verify:
            payload["integrity_issues"] = verify_session(sess)
        typer.echo(_json.dumps(payload, indent=2, ensure_ascii=False))
    else:
        console = Console()
        render_human(sess, console, verbose=verbose, with_verify=verify)

    if verify and verify_session(sess):
        raise typer.Exit(code=1)




# ----------------------------- case ------------------------------------

case_app = typer.Typer(help="Gestión de CaseManifest")
app.add_typer(case_app, name="case")


@case_app.command("parse")
def case_parse(
    text_file: Path = typer.Argument(
        ..., help="Fichero con el relato clínico en texto libre (EN/ES)."
    ),
    output_dir: Path = typer.Option(
        ..., "--out", "-o", help="Directorio donde escribir el manifest.json."
    ),
    case_id: str = typer.Option(
        None, "--case-id", help="ID del caso (si se omite, se deriva del texto)."
    ),
    json_output: bool = typer.Option(
        False, "--json", help="Imprimir el manifest completo como JSON."
    ),
) -> None:
    """Extrae un CaseManifest estructurado de un relato clínico.

    El relato se procesa con un LLM local (por defecto qwen2.5:7b vía
    Ollama). El resultado se valida contra el modelo CaseManifest y se
    escribe a disco como JSON. Si algún sample del pedigrí no aparece
    literalmente en el texto, se reporta como warning.
    """
    import json as _json

    from publicgenomicagent.tools.base import NLToCaseManifestInput
    from publicgenomicagent.tools.case_manifest import nl_to_case_manifest

    # Leer el fichero de entrada
    p = Path(text_file).expanduser().resolve()
    if not p.exists():
        typer.echo(f"error: no existe el fichero {p}", err=True)
        raise typer.Exit(code=2)

    text = p.read_text(encoding="utf-8")
    if not text.strip():
        typer.echo(f"error: el fichero {p} está vacío", err=True)
        raise typer.Exit(code=2)

    # Preparar input
    inp = NLToCaseManifestInput(
        text=text,
        case_id=case_id,
        output_dir=Path(output_dir).expanduser().resolve(),
    )

    # Llamar a la tool (dispatch con runtime porque needs_runtime=True)
    try:
        result = nl_to_case_manifest(_runtime(), inp)
    except Exception as e:  # noqa: BLE001
        typer.echo(f"error: {type(e).__name__}: {e}", err=True)
        raise typer.Exit(code=1)

    # Imprimir resumen
    console.print(f"[bold]{result.message}[/bold]")
    if result.manifest_json:
        console.print(f"[dim]manifest:[/dim] {result.manifest_json}")

    if result.samples_found:
        console.print(
            f"[dim]samples verificados:[/dim] "
            f"{', '.join(result.samples_found)}"
        )
    if result.samples_unverified:
        console.print(
            f"[yellow]samples NO verificados:[/yellow] "
            f"{', '.join(result.samples_unverified)}"
        )
    if result.warnings:
        for w in result.warnings:
            console.print(f"[yellow]· {w}[/yellow]")

    # Si --json, imprimir el manifest completo
    if json_output and result.manifest:
        typer.echo(
            _json.dumps(
                result.manifest.model_dump(mode="json"),
                indent=2,
                ensure_ascii=False,
            )
        )
