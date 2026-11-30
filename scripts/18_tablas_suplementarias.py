# -*- coding: utf-8 -*-
"""
Tablas suplementarias del manuscrito.

No calcula nada nuevo. Selecciona y reordena columnas de lo que ya produjeron
los scripts 08 y 09, para que pueda enviarse como material suplementario sin
las columnas internas de control. Si una cifra de aqui no coincide con
tabla_de_genes.csv o tabla_de_muestras.csv, el error esta en este script.

    python3 scripts/18_tablas_suplementarias.py

Salida:
    resultados/suplementario/tabla_S1_conjunto_flagelar.csv
    resultados/suplementario/tabla_S2_muestras.csv

La tabla S3 del manuscrito es resultados/genes/tabla_de_genes.csv tal cual, sin
copia, para que no haya dos versiones de la misma tabla en el repositorio.
"""
import os
import sys
import csv

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rutas  # noqa: E402

SALIDA = rutas.res("suplementario")
os.makedirs(SALIDA, exist_ok=True)


def leer(ruta):
    with open(ruta, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def escribir(nombre, columnas, filas):
    ruta = os.path.join(SALIDA, nombre)
    with open(ruta, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow([c[1] for c in columnas])
        for x in filas:
            w.writerow([x[c[0]] for c in columnas])
    print("%-42s %3d filas" % (nombre, len(filas)))


# --- Tabla S1: las 31 secuencias del conjunto flagelar -----------------------
# Una fila por gen, con los cuatro contrastes del manuscrito. El orden es por
# locus, que es el mismo que usa la figura 4.
g = leer(rutas.res("genes", "tabla_de_genes.csv"))
fl = sorted([x for x in g if x["conjunto_flagelar"] == "TRUE"], key=lambda x: x["locus"])
if len(fl) != 31:
    raise SystemExit("ABORTO: el conjunto flagelar tiene %d filas, deben ser 31" % len(fl))

COLS_S1 = [
    ("locus",            "Locus"),
    ("locus_antiguo",    "Locus antiguo"),
    ("gen",              "Gen"),
    ("producto",         "Producto anotado"),
    ("proteina",         "Proteina"),
    ("ubicacion",        "Ubicacion"),
    ("hebra",            "Hebra"),
    ("longitud_nt",      "Longitud (nt)"),
    ("TPM_Pl25",         "TPM 25 C"),
    ("TPM_Pl30",         "TPM 30 C"),
    ("TPM_Pl37",         "TPM 37 C"),
    ("log2FC_25vs30",    "log2FC 25 vs 30"),
    ("padj_25vs30",      "q 25 vs 30"),
    ("log2FC_37vs30",    "log2FC 37 vs 30"),
    ("padj_37vs30",      "q 37 vs 30"),
    ("log2FC_37vs25",    "log2FC 37 vs 25"),
    ("padj_37vs25",      "q 37 vs 25"),
    ("log2FC_pH6vspH8",  "log2FC pH 6,0 vs pH 8,2"),
    ("padj_pH6vspH8",    "q pH 6,0 vs pH 8,2"),
]
escribir("tabla_S1_conjunto_flagelar.csv", COLS_S1, fl)

# --- Tabla S2: las 23 corridas y por que entran o no al modelo ---------------
mu = leer(rutas.res("muestras", "tabla_de_muestras.csv"))
if len(mu) != 23:
    raise SystemExit("ABORTO: la tabla de muestras tiene %d filas, deben ser 23" % len(mu))

COLS_S2 = [
    ("run",                 "Corrida (SRA)"),
    ("condicion",           "Condicion"),
    ("matriz",              "Matriz de cultivo"),
    ("lecturas_procesadas", "Pares de lecturas procesados"),
    ("asignadas_CDS",       "Asignadas a CDS"),
    ("pct_CDS",             "% asignadas a CDS"),
    ("pct_senuelo",         "% asignadas al senuelo"),
    ("en_modelo",           "En el modelo"),
    ("motivo",              "Motivo"),
]
escribir("tabla_S2_muestras.csv", COLS_S2, mu)

# --- Comprobaciones ----------------------------------------------------------
# Cifras que el manuscrito cita a partir de estas tablas. Si alguna deja de
# cumplirse, el script falla en vez de escribir una tabla que contradiga R2.
sig = [x for x in fl if x["padj_37vs25"] not in ("", "NA") and float(x["padj_37vs25"]) < 0.05]
baja = [x for x in sig if float(x["log2FC_37vs25"]) < 0]
sube = [x for x in sig if float(x["log2FC_37vs25"]) > 0]
en_modelo = [x for x in mu if x["en_modelo"] == "TRUE"]
print()
print("flagelares significativos en 37 vs 25 : %d de 31" % len(sig))
print("  reprimidos                          : %d" % len(baja))
print("  inducidos                           : %d (%s)" %
      (len(sube), ", ".join(x["locus"].split("_")[-1] for x in sube)))
print("corridas en el modelo                 : %d de 23" % len(en_modelo))
for n, v, esp in (("significativos", len(sig), 31), ("reprimidos", len(baja), 30),
                  ("inducidos", len(sube), 1), ("en el modelo", len(en_modelo), 12)):
    if v != esp:
        raise SystemExit("ABORTO: %s da %d y el manuscrito dice %d" % (n, v, esp))
print("\nTodas las comprobaciones coinciden con el manuscrito.")
