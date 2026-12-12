# Transcript_genom_cruce

Source: Notion page e215a8b4d6cf44a0a64bc60090635db8

[file: https://prod-files-secure.s3.us-west-2.amazonaws.com/2d92f650-f408-4382-8fbb-30cd1d85d6d9/98cac591-c360-403e-a558-ee13503e087f/trancript_genom_cruce.py] trancript_genom_cruce.py


```javascript
import pandas as pd

# Función para cargar los datos y encontrar los nombres comunes
def find_common_hit_names(genomic_path, transcriptomic_path):
    # Cargar los archivos CSV
    genomic_data = pd.read_csv(genomic_path)
    transcriptomic_data = pd.read_csv(transcriptomic_path)

    # Encontrar los hit names comunes usando la intersección de conjuntos
    common_hits = pd.Series(list(set(genomic_data['Hit_Name']).intersection(transcriptomic_data['Hit_Name'])))

    # Crear y guardar el archivo con los hit names comunes en formato .txt
    common_hits_filename = '/mnt/data/common_hits.txt'
    common_hits.to_csv(common_hits_filename, index=False, header=['Hit_Name'])

    # Crear la tabla resumen con el número de hits únicos en cada archivo y el total de comunes
    summary = {
        'Total Transcriptomic Hits': [transcriptomic_data['Hit_Name'].nunique()],
        'Total Genomic Hits': [genomic_data['Hit_Name'].nunique()],
        'Total Common Hits': [len(common_hits)]
    }
    summary_df = pd.DataFrame(summary)

    # Guardar la tabla resumen en un archivo CSV
    summary_filename = '/mnt/data/summary_table.csv'
    summary_df.to_csv(summary_filename, index=False)

    # Devolver las rutas de los archivos de salida
    return summary_filename, common_hits_filename

# Rutas de los archivos subidos por el usuario
genomic_path = '/mnt/data/resultados_adhesin_genomica.csv'
transcriptomic_path = '/mnt/data/resultados_adhesin_transcriptomica.csv'

# Llamar a la función y obtener los resultados
summary_file, common_hits_file = find_common_hit_names(genomic_path, transcriptomic_path)

(summary_file, common_hits_file)
```

## 
