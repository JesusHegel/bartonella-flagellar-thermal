# Resultados

Secciones R1 a R6, escritas en espejo con la metodología. Toda cifra citada
aquí existe en CIFRAS_CONFIRMADAS.md y la produce un script del repositorio.

## R1. Estructura de los datos y modelo de doce muestras

El análisis de componentes principales sobre las 23 corridas separa las
muestras por matriz de cultivo y no por temperatura (Figura 1A). El primer
componente recoge el 53 por ciento de la varianza y el segundo el 16 por
ciento. El primer componente está además fuertemente correlacionado con la
fracción de lecturas asignadas a secuencias codificantes bacterianas, con un
coeficiente de 0,817, de modo que en este conjunto de datos la matriz de
cultivo y la profundidad efectiva resultan inseparables.

Por esa razón el modelo se restringió a las doce corridas de las dos series
controladas, según los criterios descritos en M3 (Figura 1B). El diseño
resultante consta de dos réplicas biológicas por condición.

## R2. Las 31 secuencias del conjunto flagelar se reprimen a temperatura de hospedero

En el contraste de 37 frente a 25 °C, que corresponde a la transición del
vector al hospedero, 488 genes del genoma cambian de abundancia con valor q
inferior a 0,05, y 207 de ellos lo hacen en más del doble.

Las 31 secuencias del conjunto flagelar declarado a priori resultan
significativas, sin excepción. Treinta disminuyen y una aumenta. Los descensos
van de −2,41 a −0,66 en logaritmo base dos, con mediana de −1,29, y 21 de las
31 superan el doble de cambio. Los mayores corresponden al interruptor del
motor FliG, con −2,41, a la proteína de la familia FliM/FliN, con −2,19, al
estátor MotA, con −2,11, a la proteína de biosíntesis FliQ, con −2,04, y a la
flagelina, con −2,01 (Figura 2A).

La única excepción es FliO, que aumenta 0,87 con valor q de 0,0015. Su
comportamiento se retoma en R6.

El resultado no depende del modelo ni del reparto de las réplicas. La
diferencia máxima del logaritmo del cambio entre el modelo de 23 muestras y el
restringido es de 0,09 sobre estas 31 secuencias, y las 31 conservan la
dirección del cambio en dos particiones independientes de las réplicas
(material suplementario).

## R3. El enriquecimiento señala al conjunto flagelar

Sobre un universo de 1 138 proteínas no redundantes con resultado, 200
resultaron inducidas y 278 reprimidas en el contraste de 37 frente a 25 °C. De
las siete categorías examinadas, la prueba hipergeométrica identifica tres
significativas.

| Categoría | Genes | Dirección | Observados | q |
|---|---|---|---|---|
| Flagelar | 31 | reprimida | 30 | 2,1 × 10⁻¹⁷ |
| Chaperona | 15 | inducida | 8 | 1,2 × 10⁻² |
| Transportador ABC | 53 | reprimida | 22 | 1,3 × 10⁻² |

Las tres no son comparables en magnitud. El conjunto flagelar se separa de las
otras dos por quince órdenes de magnitud: 30 de sus 31 secuencias están
reprimidas frente a las 7,6 que cabría esperar por azar. Las cuatro categorías
restantes, ribosoma, hierro y hemo, traducción e hipotética, no alcanzan
significancia en ninguna dirección.

El resultado se reproduce con una anotación externa e independiente de la
nuestra. En la base STRING, el término de ensamblaje flagelar de KEGG reúne 25
genes y los 25 están reprimidos, con q de 1,9 × 10⁻¹⁴, y la palabra clave de
flagelo reúne 26, los 26 reprimidos, con q de 3,3 × 10⁻¹⁵. Los 25 genes de la
vía de KEGG están todos contenidos en nuestras 31 secuencias. El conjunto
declarado a priori añade seis que llevan nombre flagelar y que KEGG no incluye
en esa vía: FliO, FliL, FlaF, FlbT, FliK y MotC.

Las 31 secuencias forman además un módulo en la red de interacciones
funcionales, con 400 aristas de puntaje combinado igual o superior a 0,4 entre
ellas, frente a una media de 13,8 y un máximo de 61 en diez mil conjuntos
aleatorios del mismo tamaño.

## R4. La represión ya está completa a 30 °C y difiere del programa de choque térmico

Los dos contrastes que toman la condición de 30 °C como referencia sitúan la
transición antes de esa temperatura.

| Contraste | Genes del genoma | En más del doble | Flagelares significativos |
|---|---|---|---|
| 25 frente a 30 °C | 423 | 146 | 30 de 31 |
| 37 frente a 30 °C | 128 | 21 | 1 de 31 |

A 25 °C el conjunto flagelar está encendido: 30 de las 31 secuencias son
significativas y 29 de ellas quedan por encima de la condición de referencia.
A 37 °C el conjunto es indistinguible de la referencia, con una sola secuencia
significativa. Esa ausencia no se debe a falta de detección, porque en ese
mismo contraste cambian 128 genes del genoma y los flagelares están
subrepresentados entre ellos. Veintitrés de las 31 alcanzan su mínimo a 30 °C.

Las chaperonas declaradas a priori recorren el intervalo en sentido contrario
(Figura 3B). Las medianas del logaritmo del cambio respecto de 30 °C son de
+1,59 a 25 °C y +0,14 a 37 °C para las 31 secuencias flagelares, y de −0,39 a
25 °C y +0,20 a 37 °C para las 14 chaperonas.

La diferencia entre ambos grupos está en la forma de las dos curvas más que en
su magnitud. El conjunto flagelar satura antes de los 30 °C, mientras que las
chaperonas principales cambian sobre todo entre 30 y 37 °C: en conteos
normalizados, la chaperonina GroEL varía un 5 por ciento entre 25 y 30 °C y se
multiplica por 4,6 entre 30 y 37 °C, y ClpB por 1,4 y por 8,3 respectivamente.
La flagelina, en el mismo rango, cae un 71 por ciento entre 25 y 30 °C y su
cambio posterior entre 30 y 37 °C no alcanza significancia en el modelo.

La separación no es completa. El factor sigma RpoH, Hsp20 y DnaK ya aumentan
entre 25 y 30 °C, por factores de 2,3, 3,1 y 1,7. Los datos muestran por tanto
dos programas con perfiles térmicos distintos, pero no permiten afirmar que
uno preceda al otro.

La mediana de las chaperonas a 37 °C es modesta porque la categoría se definió
por palabras clave sobre el producto anotado y reúne chaperonas de choque
térmico junto a otras sin relación con la temperatura. La categoría no se
recortó, por haberse declarado antes de examinar ningún resultado.

## R5. El pH no reproduce el efecto

El contraste entre pH 6,0 y pH 8,2, la mayor diferencia de pH disponible en el
diseño original, mueve una fracción del genoma comparable a la de la
temperatura: 375 genes con valor q inferior a 0,05, frente a 488 en el
contraste térmico. El efecto sobre el conjunto flagelar, en cambio, no es
comparable. Solo 6 de las 31 secuencias resultan significativas frente a 31 de
31 en temperatura (Figura 2B).

Un estímulo distinto, de magnitud semejante sobre el fondo del genoma, no
reproduce la respuesta del regulón flagelar.

## R6. El aparato flagelar se conserva solo en las especies sin Trw

De las 31 proteínas flagelares de la cepa de referencia, las cuatro especies de
los linajes L1 a L3 del género conservan las 31 como ortólogos recíprocos, y
las tres especies del linaje L4 conservan una sola (Figura 4).

| Especie | Linaje | Ortólogos recíprocos |
|---|---|---|
| *B. bacilliformis* KC583 | L1 | 31 de 31 (control) |
| *B. ancashensis* | L1 | 31 de 31 |
| *B. schoenbuchensis* | L2 | 31 de 31 |
| *B. clarridgeiae* | L3 | 31 de 31 |
| *B. tribocorum* | L4 | 1 de 31 |
| *B. quintana* | L4 | 1 de 31 |
| *B. henselae* | L4 | 1 de 31 |

El resultado coincide con el reparto conocido del sistema de secreción de tipo
cuatro Trw, presente en el linaje L4 y ausente en L1 a L3, y con la hipótesis
publicada de que su adquisición acompañó a la pérdida del flagelo. Nuestro
panel añade dos precisiones. La primera es que en los linajes L2 y L3, para los
que la literatura describe la presencia de flagelo como probable, el aparato se
conserva completo. La segunda es que en las tres especies del linaje L4 la
pérdida es casi total y no parcial.

El recuento de *B. ancashensis* coincide con el obtenido por anotación del
genoma en su descripción original, que reporta 31 genes flagelares dispuestos
en el mismo orden que en *B. bacilliformis*. Son dos métodos y dos puntos de
partida distintos.

En las tres especies del linaje L4 se detectó un segundo acierto, sobre la
ATPasa de exportación flagelar FliI, que el criterio recíproco descarta: su
búsqueda de vuelta recupera la subunidad beta de la ATP sintasa F0F1 y no FliI,
con identidad cercana al 30 por ciento y cobertura parcial. FliI pertenece a la
familia de ATPasas que incluye esa subunidad, de modo que el acierto refleja
homología de familia. Sin el criterio recíproco el recuento habría sido de 2 de
31 en lugar de 1 de 31.

La única proteína conservada en el linaje L4 es FliO, que es también la única
de las 31 que aumenta con la temperatura (R2), una de las dos que se sitúan
fuera de la región cromosómica de 45 kilobases que agrupa al resto (M4) y una
de las seis que la vía de ensamblaje flagelar de KEGG no incluye (R3). Las
cuatro observaciones son independientes entre sí y apuntan en la misma
dirección: FliO no se comporta como parte del regulón flagelar.
