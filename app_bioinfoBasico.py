import streamlit as st
import sqlite3
import pandas as pd
import json
import os
from datetime import datetime
from Bio import Entrez, SeqIO
from Bio.SeqUtils import gc_fraction
import altair as alt
import io
from urllib.error import HTTPError, URLError

# ==========================================
# 1. CONFIGURACIÓN DEL SISTEMA Y ESTILO (CSS)
# ==========================================
st.set_page_config(page_title="BioGenomics Pro", page_icon="🧬", layout="wide")
Entrez.email = "estudiante@aws.com"
DB_NAME = "bio_history.db"

os.makedirs("datos_crudos", exist_ok=True)
os.makedirs("resultados", exist_ok=True)
os.makedirs("informes", exist_ok=True)

# --- INYECCIÓN DE CSS PERSONALIZADO (LA MAGIA VISUAL) ---
def cargar_estilo_css():
    st.markdown("""
        <style>
        /* Importar fuente moderna */
        @import url('https://fonts.googleapis.com/css2?family=Roboto:wght@300;400;700&display=swap');

        html, body, [class*="css"]  {
            font-family: 'Roboto', sans-serif;
        }

        /* Título Principal con Gradiente */
        .main-title {
            font-size: 3rem;
            font-weight: 700;
            background: -webkit-linear-gradient(45deg, #00ADB5, #393E46);
            -webkit-background-clip: text;
            -webkit-text-fill-color: transparent;
            text-align: center;
            margin-bottom: 10px;
        }
        
        .sub-title {
            font-size: 1.2rem;
            color: #EEEEEE;
            text-align: center;
            margin-bottom: 30px;
        }

        /* Tarjetas de Métricas (Cards) */
        div[data-testid="stMetric"] {
            background-color: #222831;
            border: 1px solid #393E46;
            padding: 15px;
            border-radius: 10px;
            box-shadow: 2px 2px 10px rgba(0,0,0,0.5);
            transition: transform 0.2s;
        }
        
        div[data-testid="stMetric"]:hover {
            transform: scale(1.02);
            border-color: #00ADB5;
        }

        div[data-testid="stMetricLabel"] {
            color: #00ADB5 !important;
            font-size: 0.9rem !important;
        }

        div[data-testid="stMetricValue"] {
            color: #EEEEEE !important;
            font-size: 1.8rem !important;
        }

        /* Botón Analizar */
        div.stButton > button:first-child {
            background: linear-gradient(90deg, #00ADB5 0%, #007f85 100%);
            color: white;
            font-weight: bold;
            border: none;
            border-radius: 8px;
            padding: 10px 20px;
            font-size: 16px;
            transition: 0.3s;
        }

        div.stButton > button:first-child:hover {
            background: linear-gradient(90deg, #007f85 0%, #00ADB5 100%);
            box-shadow: 0 0 15px #00ADB5;
        }

        /* Alertas personalizadas */
        .stAlert {
            border-radius: 8px;
        }
        
        /* Sidebar */
        section[data-testid="stSidebar"] {
            background-color: #1a1d24;
        }

        </style>
    """, unsafe_allow_html=True)

# ==========================================
# 2. FUNCIONES DE UI (CON NUEVO DISEÑO)
# ==========================================

def render_tab_dashboard(res):
    """Pestaña 1: Dashboard Moderno"""
    
    # Validación Visual (Alertas)
    if res.get('es_ecoli', True):
        st.success(f"✅ **ORGANISMO VALIDADO:** *{res.get('organismo_detectado', 'Escherichia coli')}*")
    else:
        st.error(f"🚨 **ALERTA DE BIOSEGURIDAD:** Detectado *{res.get('organismo_detectado', 'Desconocido')}*")

    st.markdown(f"### 📋 Resumen del Proyecto\n*{res['descripcion'][:80]}...*")
    
    # Constantes
    REF_LEN, REF_GC, REF_GENES = 4641652, 50.79, 4300
    REF_CODING_PCT, REF_DENSITY = 88.0, 950
    
    # Cálculos
    len_actual = res['longitud']
    atgs = res['atg_count']
    genes = res['genes_totales']
    gc_actual = res['gc']
    densidad_genes = genes / (len_actual / 1_000_000)
    pct_codificante = (res['bases_codificantes'] / len_actual) * 100
    
    # Deltas
    d_len = len_actual - REF_LEN
    d_gc = gc_actual - REF_GC
    d_genes = genes - REF_GENES
    d_cod = pct_codificante - REF_CODING_PCT

    st.markdown("#### 🧬 Métricas de Integridad (vs K-12 MG1655)")
    k1, k2, k3, k4 = st.columns(4)
    k1.metric("Longitud (pb)", f"{len_actual:,}", f"{d_len:+,} vs Ref", delta_color="off")
    k2.metric("Contenido GC", f"{gc_actual:.2f}%", f"{d_gc:+.2f}% vs Ref", delta_color="off")
    k3.metric("Genes CDS", f"{genes:,}", f"{d_genes:+,} vs Ref", delta_color="normal")
    k4.metric("Señales ATG", f"{atgs:,}", "Inicio")

    st.markdown("---")
    st.markdown("#### 📐 Organización del Genoma")
    d1, d2, d3, d4 = st.columns(4)
    d1.metric("Densidad", f"{densidad_genes:.0f} gen/Mb", f"{densidad_genes - REF_DENSITY:.0f} vs Ref")
    d2.metric("% Codificante", f"{pct_codificante:.1f}%", f"{d_cod:+.1f}% vs Ref")
    d3.metric("Densidad ATG", f"{(atgs/(len_actual/1000)):.2f} / kb", "Frecuencia")
    d4.metric("Ratio ATG/Gen", f"{(atgs/genes):.1f} : 1", delta="Ruido", delta_color="inverse")
    
    st.markdown("---")
    
    col_graf, col_tabla = st.columns([2, 1])
    
    with col_graf:
        st.markdown("**📊 Histograma: Distribución de Tamaños**")
        df_hist = pd.DataFrame({"Tamaño (pb)": res['tamanos_genes']})
        
        chart = alt.Chart(df_hist).mark_bar(color="#00ADB5", cornerRadiusTopLeft=3, cornerRadiusTopRight=3).encode(
            x=alt.X("Tamaño (pb)", bin=alt.Bin(maxbins=50), title="Longitud (pb)"),
            y=alt.Y('count()', title="Frecuencia"),
            tooltip=['count()']
        ).properties(
            title="Distribución de Longitud de CDS"
        ).interactive()
        st.altair_chart(chart, use_container_width=True)
        
    with col_tabla:
        st.markdown("**🔢 Estadística Descriptiva**")
        stats = df_hist["Tamaño (pb)"].describe().to_frame()
        stats = stats.rename(index={
            "count": "Nº Genes", "mean": "Media", "std": "Desv. Est.", 
            "min": "Mínimo", "25%": "Q1 (25%)", "50%": "Mediana", 
            "75%": "Q3 (75%)", "max": "Máximo"
        })
        stats.columns = ["Valor (pb)"]
        st.dataframe(stats.style.format("{:.1f}"), use_container_width=True)

def render_tab_prediccion(res):
    """Pestaña 2: Predicción"""
    st.markdown("### 🤖 Algoritmo Ab Initio (Naive)")
    st.info("Comparativa: Búsqueda sintáctica 'ATG...STOP' vs Anotación NCBI.")
    
    m = res['metrics']
    total_pred = m['TP'] + m['FP']
    total_real = m['TP'] + m['FN']
    
    prec = (m['TP'] / total_pred * 100) if total_pred else 0
    rec = (m['TP'] / total_real * 100) if total_real else 0
    f1 = 2 * (prec * rec) / (prec + rec) if (prec + rec) > 0 else 0
    
    c1, c2, c3, c4 = st.columns(4)
    c1.metric("Precisión", f"{prec:.1f}%")
    c2.metric("Sensibilidad", f"{rec:.1f}%")
    c3.metric("F1-Score", f"{f1:.1f}%", delta="Bajo", delta_color="inverse")
    c4.metric("Error", f"{100-prec:.1f}%")

    st.divider()

    col_graf, col_tabla = st.columns([2, 1])
    with col_graf:
        df_conf = pd.DataFrame({
            'Clase': ['Aciertos (TP)', 'Ruido (FP)', 'Perdidos (FN)'],
            'Valor': [m['TP'], m['FP'], m['FN']],
            'Color': ['#2ECC71', '#E74C3C', '#F1C40F']
        })
        chart = alt.Chart(df_conf).mark_bar().encode(
            x=alt.X('Clase', sort=None), y='Valor', color=alt.Color('Color', scale=None, legend=None)
        ).properties(height=300)
        st.altair_chart(chart, use_container_width=True)

    with col_tabla:
        st.markdown("**Matriz de Confusión**")
        df_m = pd.DataFrame({
            "Métrica": ["Genes Reales", "Predicciones Totales", "Aciertos", "Ruido (FP)"],
            "Valor": [f"{total_real:,}", f"{total_pred:,}", f"{m['TP']:,}", f"{m['FP']:,}"]
        })
        st.table(df_m)

def render_tab_descargas(res):
    """Pestaña 3: Archivos"""
    st.success(f"✅ Procesamiento finalizado. {res['num_proteinas']} secuencias generadas.")
    
    col1, col2 = st.columns(2)
    with col1:
        st.download_button("📥 DESCARGAR FASTA", res['fasta_content'], f"{res['id']}.fasta", type="primary", use_container_width=True)
    with col2:
        st.markdown(f"""
        **Ubicación en Servidor (Linux):**
        * 📁 `~/proyecto_ecoli/resultados/{res['id']}.fasta`
        * 📄 `~/proyecto_ecoli/informes/REPORTE_{res['id']}.txt`
        """)

def render_tab_molecular(res):
    """Pestaña 4: Molecular"""
    st.markdown("### 🧬 Preferencias Evolutivas (Codones STOP)")
    
    stops = res['stops']
    total = sum(stops.values())
    if total == 0: st.error("Sin datos"); return

    p_taa = (stops['TAA'] / total) * 100
    p_tag = (stops['TAG'] / total) * 100
    p_tga = (stops['TGA'] / total) * 100
    REF_TAA, REF_TGA, REF_TAG = 64.0, 29.0, 7.0

    c1, c2, c3 = st.columns(3)
    c1.metric("TAA (Ocre)", f"{p_taa:.1f}%", f"{p_taa - REF_TAA:+.1f}% Ref")
    c2.metric("TGA (Ópalo)", f"{p_tga:.1f}%", f"{p_tga - REF_TGA:+.1f}% Ref")
    c3.metric("TAG (Ámbar)", f"{p_tag:.1f}%", f"{p_tag - REF_TAG:+.1f}% Ref")
    
    st.markdown("---")
    
    col_chart, col_data = st.columns([2, 1])
    with col_chart:
        df_s = pd.DataFrame({
            'Codón': ['TAA', 'TGA', 'TAG'], 'Conteo': [stops['TAA'], stops['TGA'], stops['TAG']],
            'Pct': [p_taa, p_tga, p_tag], 'Color': ['#E74C3C', '#F1C40F', '#F39C12']
        })
        chart = alt.Chart(df_s).mark_bar().encode(
            x='Conteo', y=alt.Y('Codón', sort='-x'), color=alt.Color('Color', scale=None),
            tooltip=['Codón', 'Conteo', alt.Tooltip('Pct', format='.1f')]
        )
        st.altair_chart(chart, use_container_width=True)
    
    with col_data:
        st.markdown("**Detalle:**")
        st.dataframe(df_s[['Codón', 'Conteo', 'Pct']].style.format({'Pct': '{:.1f}%'}), hide_index=True)

# ==========================================
# 3. BACKEND (LÓGICA)
# ==========================================

def init_db():
    conn = sqlite3.connect(DB_NAME)
    c = conn.cursor()
    c.execute('''CREATE TABLE IF NOT EXISTS analisis 
                 (id INTEGER PRIMARY KEY, accession TEXT, gc_content REAL, 
                  num_genes INTEGER, fecha TIMESTAMP, raw_data TEXT)''')
    conn.commit()
    conn.close()

def guardar_en_db(accession, gc, genes, raw_data):
    try:
        conn = sqlite3.connect(DB_NAME)
        c = conn.cursor()
        raw_light = {k: v for k, v in raw_data.items() if k != 'fasta_content'}
        c.execute("INSERT INTO analisis (accession, gc_content, num_genes, fecha, raw_data) VALUES (?, ?, ?, ?, ?)",
                  (accession, gc, genes, datetime.now(), json.dumps(raw_light)))
        conn.commit()
        conn.close()
    except: pass

def leer_historial():
    conn = sqlite3.connect(DB_NAME)
    df = pd.read_sql_query("SELECT accession, gc_content, num_genes, fecha, raw_data FROM analisis ORDER BY fecha DESC", conn)
    conn.close()
    return df

def predecir_genes_crudos(secuencia):
    orfs = []
    seq_str = str(secuencia).upper()
    n = len(seq_str)
    stops = ["TAA", "TAG", "TGA"]
    for i in range(0, n - 2, 3): 
        if seq_str[i:i+3] == "ATG": 
            for j in range(i + 3, n - 2, 3):
                if seq_str[j:j+3] in stops: 
                    if (j+3)-i >= 100: orfs.append((i, j+3))
                    break 
    return orfs

@st.cache_data(ttl=3600, show_spinner=False)
def procesar_genoma(accession_id):
    try:
        clean_id = accession_id.strip()
        if clean_id.startswith("GCA_") or clean_id.startswith("GCF_"):
            st.error(f"❌ '{clean_id}' es un Ensamblaje. Use códigos 'NC_XXXXXX' (Nucleotide).")
            return None

        try:
            handle = Entrez.efetch(db="nucleotide", id=clean_id, rettype="gbwithparts", retmode="text")
            record = SeqIO.read(handle, "genbank")
            handle.close()
        except Exception as e:
            st.error(f"❌ Error buscando '{clean_id}': {e}")
            return None

        organismo = record.annotations.get('organism', record.description)
        es_ecoli = "Escherichia coli" in organismo

        with open(f"datos_crudos/{clean_id}.gb", "w") as f: f.write(str(record))
        
        seq = record.seq
        gc = gc_fraction(seq) * 100
        genes_cds = [f for f in record.features if f.type == "CDS"]
        genes_fwd = [f for f in genes_cds if f.location.strand == 1]
        predicciones = predecir_genes_crudos(seq)
        
        set_oficial = set((int(f.location.start), int(f.location.end)) for f in genes_fwd)
        set_pred = set(predicciones)
        tp = len(set_oficial.intersection(set_pred))
        fp = len(set_pred - set_oficial)
        fn = len(set_oficial - set_pred)
        
        buffer = io.StringIO()
        n_prot = 0
        stops_reales = {"TAA": 0, "TAG": 0, "TGA": 0}

        for f in genes_cds:
            try:
                gene_seq = f.extract(seq)
                ultimo = str(gene_seq[-3:]).upper()
                if ultimo in stops_reales: stops_reales[ultimo] += 1
                trans = f.qualifiers.get('translation', [None])[0]
                if not trans: trans = str(gene_seq.translate(to_stop=True))
                locus = f.qualifiers.get('locus_tag', ['?'])[0]
                buffer.write(f">{locus}\n{trans}\n")
                n_prot += 1
            except: continue
        
        fasta_content = buffer.getvalue()
        with open(f"resultados/{clean_id}.fasta", "w") as f: f.write(fasta_content)

        tamanos = [len(f.location) for f in genes_cds]
        bases_cod = sum(tamanos)
        
        # Reporte TXT resumido
        estado = "OK (E. coli)" if es_ecoli else f"ALERTA ({organismo})"
        reporte = f"ID: {record.id}\nOrganismo: {organismo}\nEstado: {estado}\nGenes: {len(genes_cds)}"
        with open(f"informes/REPORTE_{record.id}.txt", "w", encoding="utf-8") as f: f.write(reporte)

        return {
            "id": record.id, "descripcion": record.description, "longitud": len(seq),
            "gc": gc, "atg_count": seq.count("ATG"), "genes_totales": len(genes_cds),
            "bases_codificantes": bases_cod, "metrics": {"TP": tp, "FP": fp, "FN": fn},
            "fasta_content": fasta_content, "num_proteinas": n_prot,
            "stops": stops_reales, "tamanos_genes": tamanos,
            "es_ecoli": es_ecoli, "organismo_detectado": organismo
        }
    except Exception as e:
        st.error(f"Error crítico: {e}")
        return None

# ==========================================
# 4. EJECUCIÓN PRINCIPAL
# ==========================================
cargar_estilo_css() # <--- ¡AQUÍ SE ACTIVA EL DISEÑO NUEVO!
init_db()

if 'resultados' not in st.session_state: st.session_state['resultados'] = None

with st.sidebar:
    st.markdown("<h1 style='text-align: center;'>🧬 BioGenomics</h1>", unsafe_allow_html=True)
    st.markdown("---")
    menu = st.radio("Navegación", ["🚀 Nuevo Análisis", "📂 Historial"], index=0)
    st.markdown("---")
    st.info("**Servidor:** AWS EC2 (Ubuntu)\n**Motor:** Python 3.10")

# Header Principal
st.markdown("<div class='main-title'>BioGenomics Pro</div>", unsafe_allow_html=True)
st.markdown("<div class='sub-title'>Centro de Inteligencia Genómica y Computacional</div>", unsafe_allow_html=True)

if menu == "🚀 Nuevo Análisis":
    col1, col2 = st.columns([3, 1])
    acc_input = col1.text_input("Ingrese ID GenBank (ej. NC_000913.3)", label_visibility="collapsed", placeholder="Ej: NC_000913.3")
    
    if col2.button("⚡ ANALIZAR", use_container_width=True):
        st.session_state['resultados'] = None
        with st.spinner("🚀 Iniciando secuencia de análisis..."):
            res = procesar_genoma(acc_input)
            if res:
                st.session_state['resultados'] = res
                guardar_en_db(acc_input, res['gc'], res['genes_totales'], res)
                st.toast("Análisis completado con éxito!", icon="✅")

    if st.session_state['resultados']:
        res = st.session_state['resultados']
        t1, t2, t3, t4 = st.tabs(["📊 Dashboard", "🤖 Predicción", "💾 Archivos", "🔬 Molecular"])
        with t1: render_tab_dashboard(res)
        with t2: render_tab_prediccion(res)
        with t3: render_tab_descargas(res)
        with t4: render_tab_molecular(res)

elif menu == "📂 Historial":
    st.markdown("### 🗂️ Registro de Análisis")
    df = leer_historial()
    
    if not df.empty:
        st.dataframe(df.drop(columns=['raw_data']), use_container_width=True)
        
        st.markdown("#### 📥 Exportación de Datos")
        opciones = df.apply(lambda x: f"{x['accession']}", axis=1).unique()
        sel = st.selectbox("Seleccione ID:", opciones)
        
        if sel:
            reg = df[df['accession'] == sel].iloc[0]
            data = json.loads(reg['raw_data'])
            
            c1, c2, c3 = st.columns(3)
            with c1: st.download_button("📄 Reporte TXT", f"ID: {sel}", f"REP_{sel}.txt")
            with c2: st.download_button("DATA JSON", json.dumps(data, indent=2), f"DATA_{sel}.json")
            with c3: 
                csv = pd.DataFrame([{"ID": sel, "GC": data['gc']}]).to_csv(index=False)
                st.download_button("📊 CSV Resumen", csv, f"MET_{sel}.csv")
    else:
        st.info("El historial está vacío.")