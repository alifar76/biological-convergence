

# biological-convergence
Este es un trabajo en progreso. La idea es sencilla: desarrollar un pipeline de aprendizaje automático basado en el principio de [stacking](http://mlwave.com/kaggle-ensembling-guide/) que pueda trabajar con datos de conteo generados mediante plataformas de alto rendimiento en diversas áreas de la investigación biológica. 

Antecedentes
------

El uso de un enfoque de tres modelos (basado en modelos de regresión de Poisson, Binomial Negativa y Binomial Negativa con inflación de ceros) para encontrar OTUs significativas entre dos grupos de tratamiento es una forma de analizar el conjunto de datos. En este enfoque, los grupos de tratamiento son variables explicativas y los conteos de OTU son variables de respuesta. Está implementado en [NegBinSig-Test](https://github.com/alifar76/NegBinSig-Test).

Otro enfoque consiste en utilizar modelos de regresión logística basados en regresión penalizada (como se implementa a través de Lasso y Elastic Nets). En estos enfoques, los conteos de OTU se convierten en variables explicativas y los grupos de tratamiento en la variable de respuesta, tal como se implementa en [MicrobeNets](https://github.com/alifar76/MicrobeNets).

Si, desde un punto de vista biológico, se considera que los modelos estadísticos no son más que herramientas de cribado, puede interesar saber si existe alguna convergencia biológica entre varios modelos. En tal caso, sería útil ver si encontramos un puñado de predictores significativos, independientemente de la prueba utilizada. Esto es lo que intenta hacer este pipeline a partir de la salida producida por los dos scripts de análisis descritos anteriormente.

Paquetes de R requeridos
------

- [pscl](http://cran.r-project.org/web/packages/pscl/index.html)
- [MASS](http://cran.r-project.org/web/packages/MASS/index.html)
- [foreach](http://cran.r-project.org/web/packages/foreach/index.html)
- [doMC](http://cran.r-project.org/web/packages/doMC/index.html)
- [glmnet](http://cran.r-project.org/web/packages/glmnet/index.html)

Ejecución del script
------

Para obtener ayuda sobre los parámetros de entrada para ejecutar el pipeline, que se encuentra en la carpeta ```src/```, escriba lo siguiente:

```python bio_convergence.py -h```

Entrada
------

El pipeline acepta como entrada un archivo de tabla de OTU, generado mediante [QIIME 1.8.0 (versión pública estable)](http://qiime.org/), (en formato delimitado por tabulaciones) y un archivo de mapeo/metadata estándar compatible con QIIME. 

El conjunto de datos de acceso público del [estudio lean-obese](http://www.ncbi.nlm.nih.gov/pubmed/19043404), obtenido a través de [qiita](http://qiita.ucsd.edu), se incluye con el pipeline como ejemplo.


Salida
------

La salida principal del script se denomina **convergence_trt1_trt2.txt**, donde **trt1** y **trt2** son los niveles de la variable de metadatos utilizada para la predicción.
