"""Clocked memory command trace checks paired with rank/lane electrical timing."""
from . import memory, report


def solve(spec,out=None):
    config = spec["memory"]
    timing = memory.solve(config)
    ranks = config["ranks"]
    ck = 2e6/timing["rate_mtps"]
    def cycles(obj,key,minimum=0):
        n = obj[key]
        if type(n)!=int or n<minimum:
            raise ValueError(f"Invalid cycle count for {key}")
        return n
    limits = spec["cycles"]
    t = {k:cycles(limits,k) for k in ("RCD","RAS","RP","RC","RRD","FAW","CCD","RTP","WR",
                                      "RFC","read_latency","write_latency","read_to_write",
                                      "write_to_read","rank_turn","register_delay")}
    beats = cycles(spec,"burst_transfers")
    if beats not in (8,16,32):
        raise ValueError("Select 8, 16 or 32 transfers")
    banks = cycles(spec,"banks",1)
    issued = spec["commands"]
    if not 1<=len(issued)<=100000:
        raise ValueError("Provide 1..100000 commands")
    opened,closed,activated,reads,writes,columns,refresh = {},{},{},{},{},{},{}
    recent = {k:[] for k in ranks}
    events, windows, faults = [],[],[]
    last = None
    def check(name,actual,target,index):
        if actual<target:
            faults.append(dict(command=index,rule=name,slack_cycles=actual-target,
                               slack_ps=(actual-target)*ck))
    for i,event in enumerate(issued):
        rank,op = event["rank"],event["op"]
        cycle = cycles(event,"cycle")
        if rank not in ranks or op not in ("ACT","PRE","RD","WR","REF"):
            raise ValueError("Unknown rank or command")
        if last is not None:
            if cycle<last:
                raise ValueError("Order commands by cycle")
            check("CA occupancy",cycle-last,config["command_cycles"],i)
        last = cycle
        c = cycle+t["register_delay"]
        events.append(dict(index=i,rank=rank,op=op,arrival_ps=c*ck))
        if rank in refresh:
            check("RFC",c-refresh[rank],t["RFC"],i)
        if op=="REF":
            if any(k[0]==rank for k in opened):
                check("REF requires all banks precharged",0,1,i)
            for key in closed:
                if key[0]==rank:
                    check("RP before refresh",c-closed[key],t["RP"],i)
            refresh[rank] = c
            continue
        bank = cycles(event,"bank")
        if bank>=banks:
            raise ValueError("Unknown bank")
        key = rank,bank
        events[-1]["bank"] = bank
        if op=="ACT":
            if key in opened:
                check("ACT requires closed bank",0,1,i)
                continue
            if key in closed:
                check("RP",c-closed[key],t["RP"],i)
            if key in activated:
                check("RC",c-activated[key],t["RC"],i)
            history = recent[rank]
            if history:
                check("RRD",c-history[-1],t["RRD"],i)
            if len(history)>=4:
                check("FAW",c-history[-4],t["FAW"],i)
            history.append(c)
            opened[key] = activated[key] = c
            continue
        if key not in opened:
            check(op+" requires open bank",0,1,i)
            continue
        if op=="PRE":
            check("RAS",c-opened.pop(key),t["RAS"],i)
            if key in reads:
                check("RTP",c-reads.pop(key),t["RTP"],i)
            if key in writes:
                check("WR",c-writes.pop(key),t["WR"],i)
            closed[key] = c
            continue
        check("RCD",c-opened[key],t["RCD"],i)
        if rank in columns:
            check("CCD",c-columns[rank],t["CCD"],i)
        columns[rank] = c
        direction = "read" if op=="RD" else "write"
        start = c+t[direction+"_latency"]
        end = start+beats//2
        if op=="RD":
            reads[key] = c
        else:
            writes[key] = end
        windows.append(dict(command=i,rank=rank,direction=direction,start=start,end=end,
                            start_ps=start*ck,end_ps=end*ck))
    windows.sort(key=lambda x:x["start"])
    previous = {}
    for w in windows:
        for (rank,direction),prior in previous.items():
            gap = w["start"]-prior["end"]
            check("DQ overlap",gap,0,w["command"])
            if rank!=w["rank"]:
                check("rank turn",gap,t["rank_turn"],w["command"])
            if direction!=w["direction"]:
                rule = direction+"_to_"+w["direction"]
                check(rule,gap,t[rule],w["command"])
        previous[w["rank"],w["direction"]] = w
    result = dict(headline=f"{len(faults)} schedule violations",command_count=len(events),
                  clock_ps=ck,violations=faults,commands=events,bursts=windows,
                  timing_groups=timing["groups"],failed_groups=timing["failed_groups"],
                  passed=not faults and timing["within_budget"],
                  warnings=["User cycle limits, one shared bus, initially closed banks. Electrical timing uses separate periodic patterns."]+timing["warnings"])
    if out:
        charts = [dict(name="Electrical margin by timing group",x=list(range(len(timing["groups"]))),
                       xunit="group",yunit="ps",lines=dict(margin=[v["worst_margin_ps"] for v in timing["groups"]]))]
        if windows:
            charts.append(dict(name="Bus occupancy by scheduled burst",x=list(range(len(windows))),
                               xunit="burst",yunit="ps",lines={k:[w[k] for w in windows] for k in ("start_ps","end_ps")}))
        report.render(out/"report.html","Memory command and burst checks",result,charts)
    return result
