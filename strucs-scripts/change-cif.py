#如果一个 CIF 文件中没有原子位移参数（ADP），脚本会为每个原子类型添加一个各向同性的 Uiso 参数，其默认值为 0.001。
#!/usr/bin/env python
import ase.io
import os


for file in os.listdir():
    if file.endswith(".cif"):
        atoms = ase.io.read(file)

        ADP = {}
        symbols = set(atoms.symbols)
        for i in symbols:
            ADP[i] = 0.001

        cif_file = open(file, 'r').readlines()
        stop_flag = False
        for line in cif_file:
            if "_atom_site_adp_type" in line:
                stop_flag = True
        if not stop_flag:
            with open(file, 'w') as file:
                mod_flag = False
                for line in cif_file:
                    if "_atom_site_occupancy" in line:
                        line = """    _atom_site_occupancy
   _atom_site_adp_type
    _atom_site_U_iso_or_equiv
"""
                        mod_flag = True
                    if mod_flag and "_atom" not in line:
                        line = line.strip()+" Uiso " + \
                            " %s\n" % ADP[line.split()[0]]
                    file.write(line)