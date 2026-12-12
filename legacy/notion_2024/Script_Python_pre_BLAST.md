# Script Python pre BLAST

Source: Notion page 55f9b371ba7a4502b5e23dc7ea5dbd32

#### Descarga de Herramientas y Datos:

- Descargar BLAST+: Puedes descargar BLAST+ para Linux desde la página oficial de NCBI. Una vez descargado, extrae el archivo y añade la carpeta bin a tu variable de entorno PATH. O instálalo a través de un gestor de paquetes si tu sistema lo permite.

```shell
bashCopy code
sudo apt-get install ncbi-blast+


```

- Python: Si aún no tienes Python, instálalo usando el gestor de paquetes de tu sistema. Por ejemplo:

```shell
bashCopy code
sudo apt-get install python3


```

- Descargar la Base de Datos: Puedes usar una base de datos preexistente o crear una base de datos usando makeblastdb. Para descargar una, puedes ir a la página de NCBI.

- Descargar blast2table.py: Lo más probable es que encuentres este script en un repositorio de GitHub. Ve al repositorio y descarga el archivo usando wget o git clone.

```shell
bashCopy code
git clone https://github.com/[usuario]/[repositorio].git


```

  Navega a la carpeta descargada:

```shell
bashCopy code
cd [nombre de la carpeta del repositorio]


```

#### Ejecutar BLAST:

- Ejecución del BLAST: Asegúrate de que el archivo de consulta (mi_genoma.fna en este ejemplo) y la base de datos de proteínas (protein_database en este ejemplo) estén en el mismo directorio desde donde vas a ejecutar el comando, o proporcione rutas absolutas. Ejemplo con blastp:

```shell
bashCopy code
blastp -query mi_genoma.fna -db protein_database -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore" -out blast_output.txt


```

#### Procesamiento con blast2table.py:

- Ubicación de blast2table.py: Asegúrate de estar en el mismo directorio que blast2table.py o indica la ruta completa al ejecutar el comando.

- Ejecución de blast2table.py: Ejecuta el siguiente comando para convertir la salida del BLAST a un formato tabular más manejable:

```shell
bashCopy code
python blast2table.py < blast_output.txt > blast_table.txt


```

Y eso es todo. Ahora deberías tener un archivo llamado blast_table.txt que contiene la salida del BLAST en un formato tabular más fácil de analizar.

Espero que esto te ayude a entender el proceso completo desde el principio hasta el final. ¿Hay algo más en lo que pueda asistirte?
