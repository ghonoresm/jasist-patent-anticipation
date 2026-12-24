# ==========================================
# DETECCIÓN DE OUTLIERS SEMÁNTICOS EN PATENTES
# Usando PatentSBERTa + FAISS + IsolationForest
# ==========================================
import io
import sys
import pandas as pd
import numpy as np
from sentence_transformers import SentenceTransformer
from sklearn.ensemble import IsolationForest
import faiss
import torch

# === CONFIGURACIÓN INICIAL ===
# Forzar salida UTF-8 en consola (útil en Windows)
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')

# === 1. CARGAR DATOS ===
input_file = "patentes_ket_faltantes_p2.csv"
df = pd.read_csv(input_file)

# Eliminar abstracts nulos o vacíos
df = df.dropna(subset=['patent_abstract'])
df = df[df['patent_abstract'].str.strip() != ""]
print(f"✅ Total de patentes cargadas: {len(df):,}")

# === 2. CARGAR MODELO PATENTSBERTA ===
print("📘 Cargando modelo PatentSBERTa (esto puede tardar un poco)...")
model = SentenceTransformer("AI-Growth-Lab/PatentSBERTa")

# === 3. GENERAR EMBEDDINGS ===
print("🧠 Generando embeddings de los abstracts...")
embeddings = model.encode(
    df['patent_abstract'].tolist(),
    convert_to_tensor=True,
    show_progress_bar=True,
    batch_size=64
)

# === 4. CONVERTIR A NUMPY PARA FAISS ===
emb = embeddings.cpu().numpy().astype('float32')

# === 4.1 GUARDAR EMBEDDINGS EN ARCHIVO ===
np.savez_compressed("embeddings_patentes_ket_faltantes_p2.npz", patent_id=df["patent_id"].values, emb=emb)

