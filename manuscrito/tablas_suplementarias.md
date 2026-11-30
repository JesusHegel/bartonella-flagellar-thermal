# Tablas suplementarias

Las produce `scripts/18_tablas_suplementarias.py`, que no calcula nada nuevo:
selecciona y renombra columnas de lo que ya generaron los scripts 08 y 09. El
script aborta si el conjunto flagelar deja de tener 31 secuencias, si la tabla
de muestras deja de tener 23 corridas o si los recuentos de genes
significativos dejan de coincidir con lo que afirma R2.

| Tabla | Archivo |
|---|---|
| S1 | `resultados/suplementario/tabla_S1_conjunto_flagelar.csv` |
| S2 | `resultados/suplementario/tabla_S2_muestras.csv` |
| S3 | `resultados/genes/tabla_de_genes.csv` |

La tabla S3 se entrega tal como la produce el script 08, sin copia, para que no
existan dos versiones de la misma tabla en el repositorio.

## Tabla S1. Las 31 secuencias del conjunto flagelar

Una fila por secuencia codificante del conjunto flagelar declarado a priori en
M4, ordenadas por identificador de locus. Para cada una se indica el locus
actual y el antiguo, que es el que emplea la base STRING, el símbolo del gen
cuando la anotación lo asigna, el producto anotado, el identificador de
proteína, la ubicación en el cromosoma, la hebra y la longitud.

Siguen la abundancia media en transcritos por millón en las tres condiciones de
placa y, para los cuatro contrastes del manuscrito, el logaritmo en base dos
del cambio y el valor q corregido. Los contrastes son 25 frente a 30 °C, 37
frente a 30 °C, 37 frente a 25 °C y pH 6,0 frente a pH 8,2. En todos ellos un
valor positivo indica mayor abundancia en la primera condición del par.

Las abundancias en transcritos por millón permiten comparar un mismo gen entre
condiciones, no genes distintos entre sí.

## Tabla S2. Las 23 corridas del BioProject y su asignación al modelo

Una fila por corrida, con su identificador en el SRA, la condición de cultivo,
la matriz, los pares de lecturas procesados, los asignados a secuencias
codificantes bacterianas y al señuelo, y sus porcentajes.

La columna final indica si la corrida entró en el modelo y por qué motivo. El
índice de cuantificación es un gentrome con las secuencias codificantes como
objetivo y el resto del cromosoma como señuelo, de modo que el porcentaje
asignado a secuencias codificantes mide asignación a genes y no contenido
bacteriano total.

## Tabla S3. Tabla completa de genes

Una fila por secuencia codificante del genoma de referencia. Incluye la
anotación, los indicadores de si la secuencia entró en la cuantificación, si es
analizable y si pertenece al conjunto flagelar o a alguna de las categorías
declaradas a priori, la abundancia media en transcritos por millón en las seis
condiciones del modelo, y el logaritmo del cambio y el valor q de los cuatro
contrastes.
