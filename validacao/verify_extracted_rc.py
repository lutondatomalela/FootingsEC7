"""Validate both isolated and connected studies using the extracted Windows launcher."""
from pathlib import Path
import json
import math
import subprocess
import sys
from openpyxl import load_workbook


def read(path):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))


def validate(folder, version, connected=False):
    base = Path(folder)
    data = read(base / "R03C_resultados.json")
    assert data["program_version"] == version
    assert data["design_eligible"] is False and data["da1_qualified"] is False
    html = (base / "R03C_sintese.html").read_text(encoding="utf-8")
    assert data["project_name"] in html and version in html
    pdf = (base / "R03C_memoria_estudo.pdf").read_bytes()
    assert pdf.startswith(b"%PDF-") and pdf.rstrip().endswith(b"%%EOF") and len(pdf)>10000
    wb = load_workbook(base / "R03C_resultados.xlsx", read_only=True, data_only=True)
    try:
        pads = data["summary"]["pads"]
        rows = list(wb["Fundações"].values)[1:]
        assert set(pads) == {r[0] for r in rows} == ({"P","Q"} if connected else {"P"})
        for name, car, elu, qp in rows:
            for val, key in zip((car,elu,qp),("pressure_CAR_kPa","pressure_ELU_kPa","settlement_QP_mm")):
                assert math.isclose(val,pads[name][key]["value"],rel_tol=1e-9,abs_tol=1e-9)
        if connected:
            beam = data["summary"]["beam_nm"]["V"]
            assert beam["assessment"] == "sampled" and beam["design_eligible"] is False
            assert beam["biaxial"]["checked"] > 0 and not beam["biaxial"]["unresolved"]
            label = beam["search"]["selected"]
            assert label and label in html and list(wb["Vigas Síntese"].values)[1][2] == label
            assert len(list(wb["Vigas ELS"].values)) == 9
        else:
            assert math.isclose(data["quantities"]["total"]["concrete_m3"],2.4)
    finally:
        wb.close()
    print("Validated JSON, XLSX, HTML and PDF structure:", folder)


if __name__ == "__main__":
    version = sys.argv[1]
    validate("resultados",version)
    p = read("examples/synthetic-project.json")
    s = read("examples/synthetic-settings.json")
    p["node_coordinates"]["2"] = dict(x=6,y=0)
    reg = p["foundation_registry"]
    reg.append(dict(reg[0],name="Q",nodes=["2"]))
    beam = dict(name="V",start="P",end="Q",start_node="1",end_node="2",b=.4,h=.6)
    reg.append(dict(kind="network",name="PQ",network=dict(beams=[beam])))
    rows = p["reaction_table"]["rows"]
    rows.extend([dict(row,node="2",FZ=row["FZ"]*.7) for row in rows])
    s["mesh_sets"]["m"] = [dict(names=["P","Q"],step=.3)]
    s["beam_nm"] = {"V":{"auto":dict(cover_mm=40,stirrup_mm=10,aggregate_mm=20,
                                     biaxial_divisions=4,search_limit=3,double_layer=True)}}
    for path, obj in (("beam.json",p),("config.json",s)):
        Path(path).write_text(json.dumps(obj),encoding="utf-8")
    subprocess.run([str(Path("FootingsEC7.exe").resolve()),"--r03c-study","beam.json","config.json","beam-check"],
                   check=True,timeout=120)
    validate("beam-check",version,True)

    # A deliberately impossible cover must never yield a selected arrangement.
    s["beam_nm"]["V"]["auto"]["cover_mm"] = 300
    Path("blocked.json").write_text(json.dumps(s),encoding="utf-8")
    subprocess.run([str(Path("FootingsEC7.exe").resolve()),"--r03c-study","beam.json","blocked.json","blocked-check"],
                   check=True,timeout=120)
    blocked = read("blocked-check/R03C_resultados.json")["summary"]["beam_nm"]["V"]
    assert blocked["assessment"]=="no_layout" and blocked["least_area_nm"] is None
    wb=load_workbook("blocked-check/R03C_resultados.xlsx", read_only=True, data_only=True)
    try:
        row=list(wb["Vigas Síntese"].values)[1]
        assert row[2] is None and row[1] in Path("blocked-check/R03C_sintese.html").read_text(encoding="utf-8")
    finally:
        wb.close()
    print("Validated rejection of an impossible layout")
