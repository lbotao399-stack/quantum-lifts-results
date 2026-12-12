"""Compress stage witnesses after measuring the entire production solution."""
from stage import *
import inputs,gzip
def check():
    assert inputs.verify()==116
    discovered=Path('algorithms/su3_coupled_rank_20261205/data/native-stages/discovered-50.json.gz')
    old=json.loads(gzip.decompress(discovered.read_bytes()))
    total=1
    rank=0
    rows=0
    action_count=0
    charts=0
    values=[]
    for j,(record,t) in enumerate(zip(ledger(),old["stages"],strict=True)):
        plan=json.loads(Path(f"costs/plan{j}.log").read_bytes())
        verified=json.loads(Path(f"costs/verify{j}.log").read_bytes())
        r=plan["rank"]
        assert (plan["order"],plan["target"],r)==(t["order"],t["target"],t["rank_increment"])
        assert t["selected_evaluations"]==list(range(r))
        assert plan["coordinates"]==t["evaluations"] and plan["incident"]==t["incident_variables"]
        assert [r,verified["columns"]]==t["chart_shape"]
        assert verified["columns_sha256"]==record["columns_sha256"]==t["columns_sha256"]
        assert verified["rows_sha256"]==record["rows_sha256"]==t["rows_sha256"]
        reduced=Path(f"costs/reduce{j}.log").read_text()
        det=int(re.search("determinant ([0-9]+)",reduced)[1])
        assert det==t["minor"] and 0<det<P
        total=total*det%P
        rows+=plan["coordinates"]
        rank+=r
        action_count+=plan["incident"]*r
        charts+=r*verified["columns"]
        path=B/f'{t["order"]}-{t["target"]}.values'
        assert path.stat().st_size==4*r*(plan['incident']+1)
        with path.open('rb') as f: entries=hashlib.file_digest(f,'sha256').hexdigest()
        values.append(dict(stage=j,minor=det,selected_native_sha256=entries))
    assert total==old["ordered_native_minor"]==926115 and rank==50147 and rows==100307
    assert charts==988116718 and action_count==643186292
    solved=json.loads(Path('costs/restore.log').read_bytes())
    for family in ('first','second'):
        for key in ('particular','free_variables'):
            assert solved[family][key]==old['archived_solutions'][family][key+'_sha256']
    assert solved["second"]["tested_zero_residuals"]==150441
    assert Path("costs/stop").is_file()
    for j in range(3):
        assert Path(f"costs/restart{j}.log").read_bytes()==Path(f"costs/verify{j}.log").read_bytes()
    return dict(variables=z,rank=rank,augmented_rank=rank,free=z-rank,all_evaluations=rows,
                selected=rank,implied=rows-rank,native_minor=total,chart_entries=charts,
                selected_action_entries=action_count,selected_rhs_entries=rank,
                tests=solved,witnesses=values)
if __name__=='__main__':print(json.dumps(check(),sort_keys=True))
