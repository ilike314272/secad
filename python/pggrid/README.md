# pggrid

Python interface to [`pg-grid`](../../libs/pg-grid/README.md), a reader for MATPOWER case files, and a converter from cases to studies. It needs NumPy and the compiled library.

```powershell
python python/pggrid/case.py case39.m
```
```powershell
python python/pggrid/case.py case39.m --study case39.pgstudy --ac --failures 8
```

The second command writes a study that the editor opens. Case files hold no failure data, so you choose the rates. The diagram is laid out from the connections and is not a map.

```python
import sys; sys.path.insert(0, "python")
import numpy as np, pggrid as pg
from pggrid import case

c = case.nine_bus()                       # or case.load("case118.m")
flow = pg.ac_flow(c, enforce_q=True)      # flow.vm, flow.va, flow.flow, flow.bus_q
loading, worst = pg.n1(c)                 # after each single outage
margin = pg.loading_margin(c)             # load growth until voltages collapse
plan = pg.dispatch(c, scale=[0.6, 1.0])   # plan.cost, plan.pg, plan.shed, plan.price
m = pg.Machines(c, flow, case.NINE_BUS_H, case.NINE_BUS_XD, fault_bus=6, open_branch=3)
seconds = m.critical_clearing()
amps = pg.line_rating(ambient=40, wind=0.6)
units, rates = case.rts79_units()
lole, eue, hourly = pg.adequacy(units, rates, case.rts79_daily_peaks())
```

`ac_flow_many` solves many variants of one case, with other loads, generation or outages, eight at a time. `capacity_credit` gives the load a wind, solar or storage profile can carry (ELCC). `frequency` gives the lowest frequency after losing generation, with governors and load shedding.

## Case files

Only table data is read; a case file is never run as code. A file that changes its tables with code afterwards is refused. DC lines and cost terms above the square are left out, and piecewise costs become their average slope. `notes` on the case lists what applies.

Case files are not part of this repository and have their own terms of use. Tests look for them in `PG_CASES` or `templib/`, and skip if there are none.
