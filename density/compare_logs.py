"""Optional comparison of Bitmatico's log with two local replication logs."""
import sys
from pathlib import Path
import json
from flow import UNITS, compare
from overshoot import floor
from spatial import require

def parse(path,rows):
    data=[]
    total=0
    for line in Path(path).read_text("utf8").splitlines():
        if line.startswith("total "):
            require(int(line.split()[1])==total and int(line.split()[2])==UNITS,
                    "inconsistent sum or scale")
            break
        if not line or line.startswith("#"):
            continue
        row=list(map(int,line.split()))
        require(len(row)==8 and row[:3]==rows[len(data)],"wrong input")
        total+=row[-2]
        require(total==row[-1],"wrong running total")
        data.append(row)
    else:
        raise ValueError("missing final total")
    require(len(data)==196,"wrong row count")
    return data


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    rows=json.loads(Path(__file__).with_name("rows_final.json").read_bytes())
    original,replicated,conservative=[parse(p,rows) for p in sys.argv[1:]]
    require(original==replicated,"replication differed")
    require(original[-1][-1]==5954580153067979419,"old sum")
    require([a[:6] for a in original]==[b[:6] for b in conservative],"witnesses changed")
    changed=sum(a[-2]!=b[-2] for a,b in zip(original,conservative))
    require(changed==44,"changed gains")
    baseline=conservative[-1][-1]
    require(baseline==5954580150774054488,"conservative sum")
    extra=floor(UNITS*compare(rows,baseline)[0])
    require(extra==118713376419409185,"flow comparison")
    net=baseline+extra+566580157767461933
    require(net==6639873684960925606,"conservative total")
    print("All 196 rows reproduced; 44 net gains differ in the sensitivity run.")
    print("Conservative conditional bound",f"0.{5*UNITS//8+net:022d}")

if __name__=="__main__":main()
