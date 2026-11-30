# Metodología

Secciones M3 a M7, que son las que escribe Hegel. M1 y M2 las escribe Berenice.
Toda cifra citada aquí debe existir en CIFRAS_CONFIRMADAS.md.

## M3. Control de calidad y selección de muestras

El BioProject reúne 23 corridas repartidas en diez condiciones de cultivo. El
modelo se restringió a las doce corridas de las seis condiciones que componen
las dos series controladas: la serie de temperatura en placa, con 25, 30 y
37 °C, y la serie de pH en caldo, con pH 6,0, 7,4 y 8,2. La selección se hizo
por condición y no mediante ningún umbral aplicado a corridas individuales. El
diseño resultante tiene dos réplicas biológicas por condición, que es el mínimo
con el que el modelo puede estimar la dispersión.

Tres observaciones independientes respaldan esa partición.

La primera procede del estudio original. El ARN de las seis condiciones
retenidas se secuenció en el Yale Center for Genomic Analysis y el de las
cuatro restantes en GENEWIZ. El corte entre ambos centros coincide exactamente
con el corte entre las doce corridas retenidas y las once excluidas, de modo
que el modelo queda libre de efecto de lote por centro de secuenciación. Las
corridas excluidas difieren además en el tratamiento previo del ARN: las de
células endoteliales y sangre se enriquecieron en ARN microbiano y las de
sangre se deplecionaron de globina.

La segunda es el contenido de adaptadores de las lecturas sin recortar, que son
las que entran a la cuantificación. Es el único módulo del control de calidad
que reproduce esa misma partición sin una sola excepción: los 24 archivos de
las doce corridas retenidas lo superan y los 22 archivos de las once excluidas
lo incumplen o reciben advertencia. Es la consecuencia esperable de dos
preparaciones de biblioteca independientes.

La tercera es la matriz de cultivo. Ocho de las once corridas excluidas
proceden de sangre humana o de células endoteliales, se separan del resto a lo
largo del primer componente principal (Figura 1A) y presentan fracciones muy
bajas de lecturas asignadas a secuencias codificantes bacterianas, con medias
del 4,6 y del 0,3 por ciento frente al 38,3 por ciento de las condiciones en
placa y caldo (Figura 1B). Las tres corridas restantes, las de placa con
atmósfera sanguínea, tienen una profundidad incluso superior a la de las
retenidas, del 45,5 por ciento, y quedan fuera únicamente porque su condición
no pertenece a ninguna de las dos series.

Conviene precisar qué significa aquí superar el control de calidad. Las doce
corridas del modelo superan los módulos de calidad por base, calidad por
secuencia, contenido de N y contenido de adaptadores, pero no los de contenido
por base, niveles de duplicación y contenido de GC por secuencia. Estas tres
discrepancias son conocidas y esperables en datos de RNA-seq, y se atribuyen al
cebado no aleatorio al inicio de la lectura, a la presencia de transcritos muy
abundantes y a que la composición de bases del transcriptoma no coincide con la
del genoma.

Mezclar matrices en un mismo modelo habría confundido el efecto de la
temperatura con el del soporte de cultivo, que es la fuente de variación
dominante en estos datos.

## M4. Conjunto flagelar y categorías declaradas a priori

El conjunto flagelar se fijó antes de examinar ningún dato de expresión. Se
obtuvo a partir del archivo de anotación del genoma de referencia, sin otra
entrada que ese archivo, seleccionando las secuencias codificantes cuyo
producto anotado contiene alguno de los términos flagell, chemotax, hook,
motility o basal body, sin distinguir mayúsculas de minúsculas. El resultado
son 31 secuencias codificantes, todas ellas componentes del aparato flagelar.
La única que entró por el término de quimiotaxis es la proteína MotC, que forma
parte del motor flagelar.

Veintinueve de los 31 genes se sitúan en una región contigua de unas 45
kilobases, entre las posiciones 1 154 995 y 1 199 410 del cromosoma. Los dos
restantes son FliO, a 876 kilobases, y la flagelina, a 1 077 kilobases.

Las demás categorías funcionales se definieron del mismo modo, por palabras
clave sobre el producto anotado y antes de mirar ningún resultado: ribosoma,
chaperona, transportador ABC, hierro y hemo, traducción e hipotética. Las
definiciones residen en un único archivo del repositorio, de manera que el
análisis de enriquecimiento y la tabla de genes emplean exactamente la misma
asignación. La categoría de chaperonas reúne 15 genes, uno de los cuales, FlgA,
pertenece también al conjunto flagelar; en las comparaciones entre ambos grupos
se excluye, de modo que esas comparaciones usan 14 chaperonas.

## M5. Expresión diferencial y contrastes

El análisis de expresión diferencial se realizó con DESeq2 sobre la matriz de
conteos de las doce muestras seleccionadas en M3, con la condición de cultivo
como única variable del diseño. Se descartaron los transcritos sin ninguna
lectura asignada. Los contrastes se especificaron de forma explícita mediante
`contrast = c("cond", a, b)`, de modo que el nivel de referencia del factor no
interviene en el cálculo y cada comparación queda definida únicamente por el
par solicitado. Los cambios se expresan como logaritmo en base dos del cambio,
con reducción mediante `lfcShrink` y el estimador `ashr`, y la significancia
como valor q corregido por el procedimiento de Benjamini y Hochberg, con
umbral de 0,05.

La referencia de la serie térmica es la condición de 30 °C. De las tres
temperaturas ensayadas es la única en la que la temperatura no varió durante el
traslado, ya que las tres proceden de las mismas placas incubadas cuatro días a
30 °C y fueron trasladadas durante dos horas. La condición de 25 °C corresponde
así a un descenso de cinco grados y la de 37 °C a un ascenso de siete, y tomar
25 °C como referencia habría supuesto medir contra un estado igualmente
desplazado.

Se reportan tres contrastes térmicos. Dos de ellos tienen la condición de 30 °C
como referencia, 25 frente a 30 y 37 frente a 30, y sitúan cada temperatura
respecto de la condición no desplazada. El tercero, 37 frente a 25, se conserva
porque corresponde a la transición del ciclo de vida, del vector al hospedero,
y es el que se representa en la Figura 2A. En todos los casos un valor positivo
del logaritmo del cambio indica mayor abundancia en la primera condición del
par y un valor negativo, mayor abundancia en la segunda. Invertir el orden de
un par cambia el signo del logaritmo del cambio y deja el valor q inalterado,
por lo que los tres contrastes describen la misma estructura leída desde
referencias distintas. Un cuarto contraste, pH 6,0 frente a pH 8,2, se emplea
como control de especificidad y se muestra en la Figura 2B.

## M6. Enriquecimiento

El enriquecimiento funcional se evaluó sobre el contraste de 37 frente a 25 °C.
El universo lo forman las proteínas no redundantes con resultado en DESeq2, en
total 1 138 identificadores, de los cuales 200 resultaron inducidos y 278
reprimidos con valor q inferior a 0,05.

Se aplicó una prueba hipergeométrica a cada una de las siete categorías, por
separado para genes inducidos y para genes reprimidos, y los valores p
obtenidos se corrigieron por el procedimiento de Benjamini y Hochberg.

Como segundo método, independiente de cualquier umbral de significancia, se
aplicó fgsea sobre el ordenamiento completo de los genes por logaritmo del
cambio, con un tamaño mínimo de categoría de tres genes, 100 000 permutaciones
y semilla fijada en 42. Sus resultados figuran en el material suplementario.

## M7. Genómica comparada

La conservación del aparato flagelar en el género se evaluó sobre siete
especies: *Bartonella bacilliformis* KC583, que es la cepa de referencia y
figura como control, *B. ancashensis*, *B. clarridgeiae*, *B. schoenbuchensis*,
*B. tribocorum*, *B. quintana* y *B. henselae*.

La ortología se estableció por mejor coincidencia recíproca. Para cada una de
las 31 proteínas del conjunto flagelar de KC583 se buscaron sus coincidencias
en el proteoma de cada especie mediante BLASTP, con un valor esperado máximo de
1e-5 y conservando un único alineamiento por par de secuencias. A continuación
se realizó la búsqueda de vuelta de cada acierto contra el proteoma de KC583
con los mismos criterios. Se consideró ortólogo únicamente aquel acierto cuya
mejor coincidencia de vuelta, por puntuación de bits, era la proteína de
partida. Los aciertos cuya búsqueda de vuelta recuperaba una proteína distinta
de KC583 se clasificaron como parálogos, se señalan en la figura y no se
contabilizan.

En ambas direcciones se recuperaron las cinco mejores coincidencias y la mejor
se seleccionó después por puntuación de bits, en lugar de solicitar a BLASTP un
único acierto, porque la opción que limita la salida a una sola secuencia no
garantiza que la devuelta sea la de mayor puntuación.

La topología sobre la que se representan los resultados procede de la filogenia
del género publicada por Harms y colaboradores (2017), construida por máxima
verosimilitud a partir del alineamiento concatenado de 509 genes del núcleo de
29 genomas del género y cinco especies externas, con RAxML bajo un modelo GTR+G
y 100 réplicas de arranque. Se recortó a las siete especies del panel
conservando sus relaciones y la asignación de linajes L1 a L4. No se construyó
ninguna filogenia nueva en este trabajo.
