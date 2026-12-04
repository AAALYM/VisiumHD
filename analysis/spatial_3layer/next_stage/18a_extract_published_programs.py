"""Read the original authors' supplemental XLSX tables without workbook edits."""
import argparse
import csv
from pathlib import Path
from openpyxl import load_workbook

def write(out, rows):
    with out.open("x",newline="",encoding="utf-8") as handle:
        c=csv.writer(handle)
        c.writerow(["program","gene"])
        c.writerows(rows)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    root=p.parse_args().root
    gbm=load_workbook(root/"greenwald_mmc2.xlsx",read_only=True,data_only=True)["GBM_MPs"]
    body=list(gbm.values)
    write(root/"greenwald_table_s2.csv",[(n,g) for n,vec in zip(body[0],zip(*body[1:]))
          for g in vec if isinstance(g,str)])
    ravi=load_workbook(root/"ravi_mmc2.xlsx",read_only=True,data_only=True)["Supplementary Table 2"]
    write(root/"ravi_table_s2.csv",[(n,g) for n,g in list(ravi.values)[2:]
          if isinstance(n,str) and isinstance(g,str)])
