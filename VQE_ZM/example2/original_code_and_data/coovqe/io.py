import csv,json
from pathlib import Path
DATA=Path(__file__).resolve().parents[1]/'data'
OUTPUT=Path.cwd()/'outputs'
ROOT=DATA
def read_json(p):return json.loads(Path(p).read_text(encoding='utf-8'))
def write_json(p,data):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
    p.write_text(json.dumps(data,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
def save_csv(p,rows):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
    with p.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
