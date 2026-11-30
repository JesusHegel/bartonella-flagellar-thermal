# Pies de figura

Escritos el 29 de noviembre de 2026. Cada pie describe lo que el script 12
dibuja realmente, no lo que se pretendía dibujar.

Correspondencia entre los archivos de `figuras/` y la numeración del manuscrito:

| Archivo | En el manuscrito |
|---|---|
| figura_1_flujo_de_trabajo | Suplementaria S1 |
| figura_2_muestras | Figura 1 |
| figura_3_volcanes_temperatura_y_ph | Figura 2 |
| figura_4_flagelares_y_chaperonas | Figura 3 |
| figura_5_red_string | Suplementaria S2 |
| figura_6_panel_genero | Figura 4 |

## Figura 1. Estructura de los datos y selección de muestras

(A) Análisis de componentes principales sobre los conteos transformados por
estabilización de la varianza de las 23 muestras del BioProject PRJNA647605.
Cada punto es una muestra y el color y la forma indican la matriz de cultivo.
Los ejes indican el porcentaje de varianza explicado por cada componente. La
separación principal no corresponde a la temperatura sino a la matriz de
cultivo, lo que motiva restringir el modelo a un único tipo de matriz.

(B) Lecturas asignadas a genes bacterianos en cada muestra, en millones. Cada
barra es una muestra, identificada por su condición y su número de acceso en el
SRA, y el color indica la matriz de cultivo con la misma clave que en A. Las
muestras aparecen separadas según hayan entrado en el modelo o hayan sido
excluidas. La línea discontinua situada en dos millones de lecturas es una
referencia visual y no un umbral de selección: una de las muestras retenidas
queda por debajo de ella. La selección se hizo por condición, según se describe
en M3.

## Figura 2. El efecto es específico de la temperatura y el pH no lo reproduce

Representación de volcán de dos contrastes. (A) 37 frente a 25 °C. (B) pH 6,0
frente a pH 8,2. En ambos paneles cada punto es un transcrito analizable con
valor q definido. Los puntos grises corresponden al resto del genoma y los
naranjas, a los 31 genes del conjunto flagelar declarado a priori en M4. El eje
de abscisas es el logaritmo en base dos del cambio, donde un valor positivo
indica mayor abundancia en la primera condición del par, y el de ordenadas, el
logaritmo decimal negativo del valor q. Las líneas discontinuas marcan el
umbral de significancia de q igual a 0,05 y los cambios de magnitud superior al
doble. En cada panel se indican los recuentos de genes reprimidos, inducidos y
flagelares significativos. Los dos paneles comparten la escala de ambos ejes.

## Figura 3. El regulón flagelar y las chaperonas responden a la temperatura en sentidos opuestos

(A) Mapa de calor de los 31 genes del conjunto flagelar y de las 14 chaperonas
declaradas a priori, en las tres condiciones de placa que difieren únicamente
en la temperatura. El valor representado es la puntuación Z de cada gen a
través de esas muestras, calculada sobre los conteos transformados por
estabilización de la varianza y recortada al intervalo de menos dos a dos. Las
columnas son las dos réplicas biológicas de cada temperatura. Las filas se
ordenan por la magnitud del cambio en el contraste de 37 frente a 25 °C.

(B) Logaritmo en base dos del cambio de cada gen respecto de la condición de
30 °C. Los puntos pequeños son genes individuales y los puntos grandes con
borde, la mediana de cada grupo. Las tres temperaturas son traslados
independientes de dos horas desde un mismo punto de partida y no constituyen un
curso temporal, por lo que los puntos no se unen mediante líneas. La condición
de 30 °C es la referencia y toma por construcción el valor cero.

## Figura 4. Conservación del aparato flagelar en el género Bartonella

Topología del género tomada de Harms y colaboradores (2017), recortada a las
siete especies del panel y conservando sus relaciones y la asignación de
linajes L1 a L4, que son los que define esa misma publicación. El árbol no es
un resultado de este trabajo.

Sobre esa topología, cada celda indica si la proteína flagelar de *Bartonella
bacilliformis* KC583 señalada en abscisas tiene un ortólogo recíproco en la
especie señalada en ordenadas, y el color indica el porcentaje de identidad de
ese ortólogo. Las celdas en gris indican ausencia de ortólogo recíproco. Las
cruces señalan aciertos cuya mejor coincidencia de vuelta corresponde a otra
proteína de KC583, es decir parálogos, que no se contabilizan. Entre
paréntesis, junto al nombre de cada especie, figura el número de las 31
proteínas con ortólogo recíproco.

Las cuatro especies de los linajes L1 a L3 conservan las 31 proteínas, si
bien la fila de *B. bacilliformis* KC583 corresponde a la comparación de las
proteínas consulta consigo mismas y figura como control. Las tres
del linaje L4 conservan una sola, FliO, con identidades entre 45 y 49 por
ciento y cobertura completa. El único otro acierto en esas tres especies recae
sobre FliI, la ATPasa de exportación flagelar, y se descarta por el criterio
recíproco: su búsqueda de vuelta en KC583 recupera la subunidad beta de la ATP
sintasa F0F1 y no FliI, con identidad cercana al 30 por ciento y cobertura
parcial. FliI pertenece a la familia de ATPasas que incluye esa subunidad, de
modo que el acierto refleja homología de familia y no conservación del aparato
flagelar.

## Suplementaria S1. Flujo de trabajo

PENDIENTE.

## Suplementaria S2. Red de interacciones funcionales

PENDIENTE. Advertencia: esta figura todavía no se redibuja igual dos veces, por
una inestabilidad en la colocación de las etiquetas. La red en sí es
determinista. Hay que resolverlo antes de enviar.
