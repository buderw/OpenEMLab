"""Python-only integration with an existing licensed PySeascape client."""
from math import isfinite


def open_design(client,database,*,design_options):
    """Open the vendor database and create a design view using version-specific settings."""
    if not isinstance(database,str) or not database.strip() or not isinstance(design_options,dict):
        raise ValueError("Specify a database path and design options.")
    db=client.open_db(database)
    view=db.create_design_view(**design_options)
    return db,view


def voltage_impact(client,**options):
    """Request native power-grid impact histograms with the caller's view options."""
    return client.voltage_impact.helpers.get_pgimpact_histograms(**options)


def compare(client,view,rail,instance_map,read_voltage):
    """Compare a rail domain against mapped vendor instance voltages in volts."""
    if not callable(read_voltage) or not instance_map:
        raise ValueError("Supply an instance mapping and voltage reader.")
    loads=rail["loads"]
    if set(loads)!=set(instance_map):
        raise ValueError("Map every load in this domain exactly once.")
    rows=[]
    for name,names in instance_map.items():
        if (not isinstance(names,list) or not names or
                any(not isinstance(key,str) or not key.strip() for key in names) or
                len(set(names))!=len(names)):
            raise ValueError("Supply unique instance names per load.")
        predicted=loads[name]["voltage_V"]
        for key in names:
            extracted=read_voltage(view,client.Instance(key))
            if not all(type(x) in (int,float) and isfinite(x) for x in (predicted,extracted)):
                raise ValueError("Supply finite voltage measurements in volts.")
            rows.append(dict(load=name,instance=key,rail_V=predicted,instance_V=extracted,
                             delta_V=extracted-predicted))
    return dict(rows=rows,max_abs_delta_V=max(abs(row["delta_V"]) for row in rows))
