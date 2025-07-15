#历当前目录下的所有 .cif 文件，计算每个晶体结构的理论 PDF（对分布函数），并将结果以 .txt 和 .json 两种格式保存在名为 pdf_results 的子目录中
from diffpy.pdffit2 import PdfFit
from diffpy.structure import Structure
import os
import numpy as np
import json
import csv
import pickle

def pdfgui(structure, radiation_type="X"):
    """计算PDF并返回(r, G(r))数据"""
    pc = PdfFit()
    pc.add_structure(structure)
    qmax = 100000  # Q-cutoff (1/Å)
    qdamp = 0.0001  # Q分辨率因子
    rmin, rmax, npts = 0.01, 20.0, 1000  # r范围和点数
    pc.alloc(radiation_type, qmax, qdamp, rmin, rmax, npts)
    pc.calc()
    r = pc.getR()
    gr = pc.getpdf_fit()
    return np.column_stack((r, gr))  # 返回二维数组 (r, G(r))

# ===== 数据存储方案 =====
    """文本格式存储（人类可读）"""
    np.savetxt(filename, data, fmt=fmt, delimiter=',',
               header="r(Å),G(r)")

def save_json(filename, data):
    """JSON格式存储（结构化数据）"""
    result = {
        "r_values": data[:,0].tolist(),
        "gr_values": data[:,1].tolist()
    }
    with open(filename, 'w') as f:
        json.dump(result, f, indent=2)

def save_csv(filename, data):
    """CSV格式存储（通用性好）"""
    with open(filename, 'w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(["r(Å)", "G(r)"])
        writer.writerows(data)


# ===== 主处理流程 =====
if __name__ == "__main__":
    # 创建输出目录
    os.makedirs("pdf_results", exist_ok=True)

    for file in os.listdir('.'):
        if file.endswith(".cif"):
            try:
                # 读取CIF文件
                structure = Structure()
                structure.read(file)
                base_name = os.path.splitext(file)[0]

                # 计算PDF数据
                gr_data = pdfgui(structure)

                # 多格式存储结果
                save_text(f"pdf_results/{base_name}.txt", gr_data)
                save_json(f"pdf_results/{base_name}.json", gr_data)

                print(f" 成功处理: {file} -> 输出3种格式数据")

            except Exception as e:
                print(f" 处理失败 [{file}]: {str(e)}")
