# Metodología

Secciones M3 a M7, que son las que escribe Hegel. M1 y M2 las escribe Berenice.
Toda cifra citada aquí debe existir en CIFRAS_CONFIRMADAS.md.

## M3. Control de calidad y selección de muestras

PENDIENTE.

Tres criterios, por ese orden: matriz de cultivo, centro de secuenciación y
profundidad. Mencionar que el diseño queda en dos réplicas biológicas por
condición.

## M4. Conjunto flagelar y categorías declaradas a priori

PENDIENTE.

Lo esencial: el conjunto de 31 genes y las categorías se definieron por
palabras clave sobre el producto anotado antes de mirar ningún resultado de
expresión. Es la declaración previa lo que da valor al resto.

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

PENDIENTE.

Prueba hipergeométrica. El análisis con fgsea pasa a material suplementario.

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
