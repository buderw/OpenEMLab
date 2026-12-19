"""Explicit Python adapter for an existing caller-owned PySherlock connection."""
from pathlib import Path

ANALYSES=("PTHFatigue","ThermalDerating","SemiconductorWearout","ComponentFailureMode")


def _label(s):
    if not isinstance(s,str) or not s.strip():
        raise ValueError("Expected nonempty project, assembly, phase and event names.")
    return s


def run(client,project,assembly,phases,analyses,*,archive=None,analysis_types=None):
    """Run selected thermal reliability cases and optionally request a project export."""
    project,assembly=_label(project),_label(assembly)
    if not isinstance(phases,dict) or not phases:
        raise ValueError("Supply a thermal event map.")
    params=[]
    for name,events in phases.items():
        if not isinstance(events,list) or not events:
            raise ValueError("Supply a nonempty event list per phase.")
        params.append((_label(name),[_label(e) for e in events]))
    if (not isinstance(analyses,list) or not analyses or any(a not in ANALYSES for a in analyses)
            or len(set(analyses))!=len(analyses)):
        raise ValueError("Select distinct supported reliability analyses.")
    if archive is not None:
        archive=Path(archive)
        if not archive.is_absolute() or archive.suffix.lower()!=".zip" or archive.exists():
            raise ValueError("Use a fresh absolute project archive path ending in .zip.")
    if analysis_types is None:
        from ansys.api.sherlock.v0 import SherlockAnalysisService_pb2
        analysis_types=SherlockAnalysisService_pb2.RunAnalysisRequest.Analysis.AnalysisType
    types=[getattr(analysis_types,a) for a in analyses]
    responses={}
    for label,kind in zip(analyses,types):
        responses[label]=client.analysis.run_analysis(project=project,cca_name=assembly,
                                                      analyses=[(kind,params)])
    if archive is not None:
        responses["export"]=client.project.export_project(
            project_name=project,export_design_files=False,export_result_files=True,
            export_archive_results=True,export_user_files=False,export_log_files=False,
            export_system_data=False,export_file_dir=str(archive.parent),export_file_name=archive.name)
    return responses
