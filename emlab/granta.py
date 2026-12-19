"""Read point attributes from a caller-owned Granta MI Toolkit session."""
from copy import deepcopy
import math


def _point(record,key,units):
    value=record.attributes[key]
    x=value.value
    if type(x) not in (int,float) or not math.isfinite(x):
        raise ValueError("Expected a populated scalar point attribute for "+key)
    if value.unit not in units:
        raise ValueError("Unsupported unit for "+key)
    return float(x)*units[value.unit]


def dielectric(session,db_key,hguid,*,dk,df):
    """Return one constant dielectric for a pair or material_library entry."""
    material=session.get_db(db_key=db_key).get_record_by_id(hguid=hguid)
    er=_point(material,dk,{None:1,"1":1})
    loss=_point(material,df,{None:1,"1":1,"%":.01})
    if not 1<=er<=1000 or not 0<=loss<=1:
        raise ValueError("Check permittivity or loss tangent")
    return dict(er=er,tan_delta=loss,dielectric_model="constant")


def resistivity(session,db_key,hguid,*,conductivity):
    material=session.get_db(db_key=db_key).get_record_by_id(hguid=hguid)
    sigma=_point(material,conductivity,{"S/m":1,"MS/m":1e6})
    if not 1<=sigma<=1e12:
        raise ValueError("Check conductor conductivity")
    return 1/sigma


def pair_input(session,spec,substrate,foil=None):
    """Map a homogeneous pair with optional conductor data without retaining a client."""
    if any(k in spec for k in ("below_layers","above_layers","gap_material","reference_hz",
                               "relaxation_low_hz","relaxation_high_hz","epsilon_infinity","poles","table")):
        raise ValueError("Use a homogeneous pair template or map named records via dielectric()")
    result=deepcopy(spec)
    result.update(dielectric(session,**substrate))
    if foil is not None:
        result["rho_ohm_m"]=resistivity(session,**foil)
    return result
