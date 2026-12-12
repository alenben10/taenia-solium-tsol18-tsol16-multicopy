# Descargar BLAST en Environment

Source: Notion page 293b3d129ce0430aa0329e0a8a720410

```javascript
(base) mendeleiev@mendeleiev:~$ conda activate transcriptomics
```


Para instalar BLAST en tu entorno transcriptomics utilizando Conda, sigue estos pasos. BLAST (Basic Local Alignment Search Tool) es una herramienta de alineación que permite realizar búsquedas de similitud contra bases de datos de secuencias. Conda puede instalar BLAST fácilmente desde el canal Bioconda, que contiene paquetes bioinformáticos populares.

#### Paso 1: Asegúrate de que Bioconda esté configurado correctamente

Primero, si aún no has configurado Bioconda y Conda-Forge (Bioconda depende de algunos paquetes en Conda-Forge), debes agregarlos a tus canales Conda en el orden correcto. Puedes hacer esto con los siguientes comandos:

```shell
bashCopy code
conda config --add channels defaults
conda config --add channels bioconda
conda config --add channels conda-forge


```

Este orden asegura que las dependencias se resuelvan correctamente y se elijan las versiones de los paquetes que son compatibles entre sí.

#### Paso 2: Instalar BLAST

Una vez configurados los canales, puedes instalar BLAST en tu entorno activo (transcriptomics) con el siguiente comando:

```shell
bashCopy code
conda install blast


```

Conda resolverá las dependencias, te mostrará qué paquetes instalará/actualizará, y te pedirá confirmación para proceder. Acepta y espera a que termine la instalación.

#### Paso 3: Verificar la Instalación

Después de la instalación, puedes verificar que BLAST se instaló correctamente consultando su versión o solicitando ayuda para ver que el comando se reconoce:

```shell
bashCopy code
blastn -help


```

o

```shell
bashCopy code
blastn -version


```

Estos comandos deberían mostrar la ayuda de blastn o su versión, indicando que BLAST se ha instalado correctamente en tu entorno transcriptomics.

Ahora estás listo para usar BLAST para tus análisis bioinformáticos. Recuerda, BLAST tiene muchas herramientas y opciones. Por ejemplo, blastn para alinear secuencias de nucleótidos, blastp para proteínas, etc. Consulta la documentación de BLAST para más detalles sobre cómo realizar tus análisis específicos.
