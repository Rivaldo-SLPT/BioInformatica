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
# CONFIGURACIÓN DEL SISTEMA
# ==========================================
st.set_page_config(page_title="BioGenomics Pro", page_icon="🧬", layout="wide")
Entrez.email = "estudiante@aws.com"

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DB_NAME = os.path.join(SCRIPT_DIR, "bio_history.db")

os.makedirs(os.path.join(SCRIPT_DIR, "datos_crudos"), exist_ok=True)
os.makedirs(os.path.join(SCRIPT_DIR, "resultados"), exist_ok=True)
os.makedirs(os.path.join(SCRIPT_DIR, "informes"), exist_ok=True)

# Tema por defecto
if 'theme' not in st.session_state:
    st.session_state.theme = 'dark'

# ==========================================
# CSS DINÁMICO (pestañas grandes + neón centradas)
# ==========================================
def cargar_estilo_css():
    if st.session_state.theme == 'dark':
        bg_color = "#0e1117"
        text_color = "#e0e0e0"
        card_bg = "rgba(30, 38, 50, 0.82)"
        accent = "#00ADB5"
        gradient_start = "#00ADB5"
        gradient_end = "#007f85"
        shadow = "rgba(0, 173, 181, 0.45)"
        border_color = "rgba(57, 62, 70, 0.65)"
        metric_value_color = "#ffffff"
        alert_bg = "rgba(30,38,50,0.75)"
        neon_glow = "#00ADB5"
        neon_glow_strong = "#00ADB5dd"
    else:
        bg_color = "#f0f2f5"
        text_color = "#111111"
        card_bg = "rgba(255, 255, 255, 0.94)"
        accent = "#006d75"
        gradient_start = "#009faf"
        gradient_end = "#006d75"
        shadow = "rgba(0, 0, 0, 0.14)"
        border_color = "rgba(180, 180, 180, 0.55)"
        metric_value_color = "#000000"
        alert_bg = "rgba(255,255,255,0.85)"
        neon_glow = "#009faf"
        neon_glow_strong = "#009fafdd"

    st.markdown(f"""
    <style>
    @import url('https://fonts.googleapis.com/css2?family=Inter:wght@300;400;500;600;700&display=swap');

    :root, html, body, [class*="css"], .st-emotion-cache-*, 
    .stMarkdown, p, h1, h2, h3, h4, h5, h6, span, label, div, 
    .stAlert, .stInfo, .stSuccess, .stError {{
        font-family: 'Inter', sans-serif !important;
        color: {text_color} !important;
    }}

    body {{
        background-color: {bg_color};
        overflow: hidden;
    }}

    .molecular-bg {{
        position: fixed;
        inset: 0;
        z-index: -1;
        opacity: {0.07 if st.session_state.theme == 'light' else 0.12};
        pointer-events: none;
        background: 
            radial-gradient(circle at 15% 25%, {accent}05 0%, transparent 40%),
            radial-gradient(circle at 85% 75%, {accent}05 0%, transparent 40%);
    }}

    .particles .particle {{
        background: {accent};
        opacity: {0.35 if st.session_state.theme == 'light' else 0.55};
    }}

    .stAppViewContainer {{
        background: {card_bg};
        backdrop-filter: blur(14px);
        -webkit-backdrop-filter: blur(14px);
        border-radius: 18px;
        padding: 28px;
        margin: 24px auto;
        max-width: 94%;
        box-shadow: 0 10px 40px {shadow};
        border: 1px solid {border_color};
    }}

    .main-title {{
        font-size: 3.8rem;
        font-weight: 800;
        background: linear-gradient(90deg, {gradient_start}, {gradient_end});
        -webkit-background-clip: text;
        -webkit-text-fill-color: transparent;
        text-align: center;
        margin: 0 0 16px;
        text-shadow: 0 0 15px {shadow};
        transition: transform 0.4s ease;
    }}

    .main-title:hover {{
        transform: scale(1.03);
    }}

    .sub-title {{
        font-size: 1.5rem;
        opacity: 0.92;
        text-align: center;
        margin-bottom: 40px;
    }}

    /* PESTAÑAS GRANDES + NEÓN + CENTRADAS */
    .stTabs [data-baseweb="tab-list"] {{
        justify-content: center !important;
        background: rgba(10, 15, 25, 0.92) !important;
        border-radius: 16px !important;
        padding: 14px 30px !important;
        margin: 0 auto 28px auto !important;
        width: fit-content !important;
        box-shadow: 0 10px 40px rgba(0, 173, 181, 0.35) !important;
        border: 1px solid rgba(0, 173, 181, 0.5) !important;
        gap: 12px !important;
    }}

    .stTabs [data-testid="stTab"] {{
        font-size: 1.4rem !important;
        font-weight: 700 !important;
        padding: 20px 48px !important;
        min-width: 220px !important;
        border-radius: 12px !important;
        background: rgba(0, 173, 181, 0.12) !important;
        color: {neon_glow} !important;
        text-shadow: 0 0 12px {neon_glow}aa !important;
        border: 2px solid {neon_glow}66 !important;
        transition: all 0.4s ease !important;
        box-shadow: 0 0 20px {neon_glow}44, inset 0 0 12px {neon_glow}22 !important;
    }}

    .stTabs [data-testid="stTab"]:hover {{
        background: linear-gradient(135deg, {neon_glow}99, {neon_glow_strong}) !important;
        color: white !important;
        transform: scale(1.12) translateY(-5px) !important;
        box-shadow: 0 0 45px {neon_glow}dd, 0 0 70px {neon_glow}88 inset !important;
        text-shadow: 0 0 18px white, 0 0 28px {neon_glow} !important;
        border-color: white !important;
    }}

    .stTabs [data-testid="stTab"][aria-selected="true"] {{
        background: linear-gradient(135deg, {neon_glow}, {gradient_end}) !important;
        color: white !important;
        box-shadow: 0 0 50px {neon_glow}ff, 0 0 80px {neon_glow}bb inset !important;
        transform: scale(1.15) translateY(-6px) !important;
        border: 2px solid white !important;
        text-shadow: 0 0 20px white !important;
    }}

    .stTabs [data-testid="stTabIndicator"] {{
        background: linear-gradient(90deg, transparent, {neon_glow}, {neon_glow}, transparent) !important;
        height: 7px !important;
        border-radius: 4px !important;
        box-shadow: 0 0 30px {neon_glow}, 0 0 60px {neon_glow}cc !important;
        animation: pulse-line 3.5s infinite ease-in-out;
    }}

    @keyframes pulse-line {{
        0%, 100% {{ opacity: 0.75; transform: scaleX(0.9); }}
        50% {{ opacity: 1; transform: scaleX(1.08); }}
    }}

    /* Métricas */
    div[data-testid="stMetric"] {{
        background: {card_bg};
        border: 1px solid {border_color};
        padding: 24px;
        border-radius: 16px;
        box-shadow: 0 6px 20px {shadow};
        transition: all 0.3s;
    }}

    div[data-testid="stMetric"]:hover {{
        transform: scale(1.07);
        border-color: {accent};
    }}

    div[data-testid="stMetricLabel"] {{ color: {accent} !important; font-size: 1.1rem !important; }}
    div[data-testid="stMetricValue"] {{ color: {metric_value_color} !important; font-size: 2.2rem !important; font-weight: 700; }}

    /* Sidebar */
    section[data-testid="stSidebar"] {{
        background: {card_bg};
        backdrop-filter: blur(12px);
        padding: 28px !important;
        width: 340px !important;
        border-right: 1px solid {border_color};
    }}

    section[data-testid="stSidebar"] * {{ color: {text_color} !important; }}

    /* Radio */
    .stRadio > div > label {{
        background: rgba(255,255,255,0.10) if '{st.session_state.theme}' == 'dark' else rgba(0,0,0,0.04);
        border: 1px solid {border_color};
        border-radius: 16px;
        padding: 20px 28px;
        font-size: 1.3rem;
        cursor: pointer;
        transition: all 0.35s ease;
        box-shadow: 0 8px 20px rgba(0,0,0,0.18);
        color: {text_color} !important;
    }}

    .stRadio > div > label:hover {{
        background: linear-gradient(90deg, {gradient_start}, {gradient_end});
        border-color: {accent};
        color: white !important;
        box-shadow: 0 0 25px {accent}80;
        transform: translateY(-5px);
    }}

    /* Alertas */
    .stAlert, .stInfo, .stSuccess, .stError {{
        background-color: {alert_bg} !important;
        color: {text_color} !important;
        border-radius: 10px;
    }}

    /* Botón */
    div.stButton > button:first-child {{
        background: linear-gradient(90deg, {gradient_start} 0%, {gradient_end} 100%);
        color: white;
        font-weight: 600;
        border: none;
        border-radius: 12px;
        padding: 16px 32px;
        font-size: 1.15rem;
        transition: all 0.3s;
    }}

    div.stButton > button:first-child:hover {{
        box-shadow: 0 0 25px {accent}90;
        transform: translateY(-3px);
    }}

    </style>
    """, unsafe_allow_html=True)

# Fondo partículas
def fondo_molecular():
    st.markdown("""
    <div class="molecular-bg">
        <div class="particles">
            <div class="particle" style="left:8%; top:12%; animation-duration:45s;"></div>
            <div class="particle" style="left:22%; top:48%; animation-duration:52s; animation-delay:6s;"></div>
            <div class="particle" style="left:65%; top:18%; animation-duration:38s; animation-delay:10s;"></div>
            <div class="particle" style="left:88%; top:72%; animation-duration:48s; animation-delay:14s;"></div>
            <div class="particle" style="left:35%; top:82%; animation-duration:55s; animation-delay:3s;"></div>
            <div class="particle" style="left:4%; top:65%; animation-duration:42s; animation-delay:8s;"></div>
            <div class="particle" style="left:78%; top:35%; animation-duration:50s; animation-delay:12s;"></div>
        </div>
    </div>
    """, unsafe_allow_html=True)

# ==========================================
# FUNCIONES DE RENDERIZADO DE PESTAÑAS
# ==========================================
def render_tab_dashboard(res):
    if res.get('es_ecoli', True):
        st.success(f"✅ **ORGANISMO VALIDADO:** *{res.get('organismo_detectado', 'Escherichia coli')}*")
    else:
        st.error(f"🚨 **ALERTA DE BIOSEGURIDAD:** Detectado *{res.get('organismo_detectado', 'Desconocido')}*")
    
    st.markdown(f"### 📋 Resumen del Proyecto\n*{res['descripcion'][:80]}...*")
    
    REF_LEN, REF_GC, REF_GENES = 4641652, 50.79, 4300
    REF_CODING_PCT, REF_DENSITY = 88.0, 950
    
    len_actual = res['longitud']
    atgs = res['atg_count']
    genes = res['genes_totales']
    gc_actual = res['gc']
    densidad_genes = genes / (len_actual / 1_000_000)
    pct_codificante = (res['bases_codificantes'] / len_actual) * 100
    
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
        chart = alt.Chart(df_hist).mark_bar(color="#00ADB5", cornerRadiusTopLeft=4, cornerRadiusTopRight=4).encode(
            x=alt.X("Tamaño (pb)", bin=alt.Bin(maxbins=50), title="Longitud (pb)"),
            y=alt.Y('count()', title="Frecuencia"),
            tooltip=['count()']
        ).properties(title="Distribución de Longitud de CDS").interactive()
        st.altair_chart(chart, use_container_width=True)
    
    with col_tabla:
        st.markdown("**🔢 Estadística Descriptiva**")
        stats = df_hist["Tamaño (pb)"].describe().to_frame()
        stats = stats.rename(index={"count": "Nº Genes", "mean": "Media", "std": "Desv. Est.", "min": "Mínimo", "25%": "Q1", "50%": "Mediana", "75%": "Q3", "max": "Máximo"})
        stats.columns = ["Valor (pb)"]
        st.dataframe(stats.style.format("{:.1f}"), use_container_width=True)


def render_tab_prediccion(res):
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
        ).properties(height=320)
        st.altair_chart(chart, use_container_width=True)
    
    with col_tabla:
        st.markdown("**Matriz de Confusión**")
        df_m = pd.DataFrame({
            "Métrica": ["Genes Reales", "Predicciones Totales", "Aciertos", "Ruido (FP)"],
            "Valor": [f"{total_real:,}", f"{total_pred:,}", f"{m['TP']:,}", f"{m['FP']:,}"]
        })
        st.table(df_m)


def render_tab_descargas(res):
    st.success(f"✅ Procesamiento finalizado. {res['num_proteinas']} secuencias generadas.")
    
    col1, col2 = st.columns(2)
    with col1:
        st.download_button(
            "📥 DESCARGAR FASTA",
            res['fasta_content'],
            f"{res['id']}.fasta",
            type="primary",
            use_container_width=True
        )
    with col2:
        st.markdown(f"""
        **Ubicación en Servidor:**
        • 📁 `~/proyecto_ecoli/resultados/{res['id']}.fasta`
        • 📄 `~/proyecto_ecoli/informes/REPORTE_{res['id']}.txt`
        """)


def render_tab_molecular(res):
    st.markdown("### 🧬 Preferencias Evolutivas (Codones STOP)")
    
    stops = res['stops']
    total = sum(stops.values())
    if total == 0:
        st.error("Sin datos")
        return
    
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
            'Codón': ['TAA', 'TGA', 'TAG'],
            'Conteo': [stops['TAA'], stops['TGA'], stops['TAG']],
            'Pct': [p_taa, p_tga, p_tag],
            'Color': ['#E74C3C', '#F1C40F', '#F39C12']
        })
        chart = alt.Chart(df_s).mark_bar().encode(
            x='Conteo',
            y=alt.Y('Codón', sort='-x'),
            color=alt.Color('Color', scale=None),
            tooltip=['Codón', 'Conteo', alt.Tooltip('Pct', format='.1f')]
        )
        st.altair_chart(chart, use_container_width=True)
    
    with col_data:
        st.markdown("**Detalle:**")
        st.dataframe(
            df_s[['Codón', 'Conteo', 'Pct']].style.format({'Pct': '{:.1f}%'}),
            hide_index=True
        )

# ==========================================
# BACKEND
# ==========================================
def init_db():
    try:
        if os.path.exists(DB_NAME):
            os.chmod(DB_NAME, 0o664)
        os.chmod(SCRIPT_DIR, 0o775)
        
        conn = sqlite3.connect(DB_NAME)
        c = conn.cursor()
        c.execute('''CREATE TABLE IF NOT EXISTS analisis
                     (id INTEGER PRIMARY KEY, accession TEXT, gc_content REAL,
                      num_genes INTEGER, fecha TIMESTAMP, raw_data TEXT)''')
        conn.commit()
        conn.close()
    except Exception as e:
        st.sidebar.error(f"Error DB: {str(e)}")
        st.sidebar.error(f"Ruta: {DB_NAME}")
        raise

def guardar_en_db(accession, gc, genes, raw_data):
    try:
        conn = sqlite3.connect(DB_NAME)
        c = conn.cursor()
        raw_light = {k: v for k, v in raw_data.items() if k != 'fasta_content'}
        c.execute("INSERT INTO analisis (accession, gc_content, num_genes, fecha, raw_data) VALUES (?, ?, ?, ?, ?)",
                  (accession, gc, genes, datetime.now(), json.dumps(raw_light)))
        conn.commit()
        conn.close()
    except Exception as e:
        st.error(f"Error al guardar: {str(e)}")

def leer_historial():
    try:
        conn = sqlite3.connect(DB_NAME)
        df = pd.read_sql_query("SELECT accession, gc_content, num_genes, fecha, raw_data FROM analisis ORDER BY fecha DESC", conn)
        conn.close()
        return df
    except:
        return pd.DataFrame()

def predecir_genes_crudos(secuencia):
    orfs = []
    seq_str = str(secuencia).upper()
    n = len(seq_str)
    stops = ["TAA", "TAG", "TGA"]
    for i in range(0, n - 2, 3):
        if seq_str[i:i+3] == "ATG":
            for j in range(i + 3, n - 2, 3):
                if seq_str[j:j+3] in stops:
                    if (j+3)-i >= 100:
                        orfs.append((i, j+3))
                    break
    return orfs

@st.cache_data(ttl=3600)
def procesar_genoma(accession_id):
    try:
        clean_id = accession_id.strip()
        if clean_id.startswith(("GCA_", "GCF_")):
            st.error("Use códigos NC_ (nucleotide), no ensamblajes GCA/GCF.")
            return None
        
        handle = Entrez.efetch(db="nucleotide", id=clean_id, rettype="gbwithparts", retmode="text")
        record = SeqIO.read(handle, "genbank")
        handle.close()
        
        organismo = record.annotations.get('organism', record.description)
        es_ecoli = "Escherichia coli" in organismo
        
        seq = record.seq
        gc = gc_fraction(seq) * 100
        genes_cds = [f for f in record.features if f.type == "CDS"]
        genes_fwd = [f for f in genes_cds if f.location.strand == 1]
        predicciones = predecir_genes_crudos(seq)
        
        set_oficial = set((int(f.location.start), int(f.location.end)) for f in genes_fwd)
        set_pred = set(predicciones)
        tp = len(set_oficial & set_pred)
        fp = len(set_pred - set_oficial)
        fn = len(set_oficial - set_pred)
        
        buffer = io.StringIO()
        n_prot = 0
        stops_reales = {"TAA": 0, "TAG": 0, "TGA": 0}
        for f in genes_cds:
            try:
                gene_seq = f.extract(seq)
                ultimo = str(gene_seq[-3:]).upper()
                if ultimo in stops_reales:
                    stops_reales[ultimo] += 1
                trans = f.qualifiers.get('translation', [None])[0]
                if not trans:
                    trans = str(gene_seq.translate(to_stop=True))
                locus = f.qualifiers.get('locus_tag', ['?'])[0]
                buffer.write(f">{locus}\n{trans}\n")
                n_prot += 1
            except:
                continue
        
        fasta_content = buffer.getvalue()
        
        tamanos = [len(f.location) for f in genes_cds]
        bases_cod = sum(tamanos)
        
        return {
            "id": record.id,
            "descripcion": record.description,
            "longitud": len(seq),
            "gc": gc,
            "atg_count": seq.count("ATG"),
            "genes_totales": len(genes_cds),
            "bases_codificantes": bases_cod,
            "metrics": {"TP": tp, "FP": fp, "FN": fn},
            "fasta_content": fasta_content,
            "num_proteinas": n_prot,
            "stops": stops_reales,
            "tamanos_genes": tamanos,
            "es_ecoli": es_ecoli,
            "organismo_detectado": organismo
        }
    except Exception as e:
        st.error(f"Error en procesamiento: {e}")
        return None

# ==========================================
# EJECUCIÓN PRINCIPAL
# ==========================================
fondo_molecular()
cargar_estilo_css()
init_db()

with st.sidebar:
    st.markdown("<h1 style='text-align:center;'>🧬 BioGenomics</h1>", unsafe_allow_html=True)
    st.markdown("---")
    
    theme_icon = "☀️ Modo Claro" if st.session_state.theme == 'dark' else "🌙 Modo Oscuro"
    if st.button(theme_icon, use_container_width=True, key="toggle_theme"):
        st.session_state.theme = 'light' if st.session_state.theme == 'dark' else 'dark'
        st.rerun()
    
    st.markdown("---")
    menu = st.radio("Navegación", ["🚀 Nuevo Análisis", "📂 Historial"], index=0)
    st.markdown("---")
    st.info("**Servidor:** AWS EC2 (Ubuntu)  \n**Motor:** Python 3.12")

st.markdown("<div class='main-title'>BioGenomics Pro</div>", unsafe_allow_html=True)
st.markdown("<div class='sub-title'>Centro de Inteligencia Genómica y Computacional</div>", unsafe_allow_html=True)

if menu == "🚀 Nuevo Análisis":
    col1, col2 = st.columns([3, 1])
    acc_input = col1.text_input("ID GenBank (ej. NC_000913.3)", placeholder="Ej: NC_000913.3", label_visibility="collapsed")
    
    if col2.button("⚡ ANALIZAR", use_container_width=True):
        with st.spinner("Procesando genoma..."):
            res = procesar_genoma(acc_input)
            if res:
                st.session_state['resultados'] = res
                guardar_en_db(acc_input, res['gc'], res['genes_totales'], res)
                st.toast("Análisis completado", icon="✅")
    
    if 'resultados' in st.session_state and st.session_state['resultados']:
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
        
        st.markdown("#### Exportar")
        opciones = df['accession'].unique()
        sel = st.selectbox("Seleccionar análisis:", opciones)
        
        if sel:
            reg = df[df['accession'] == sel].iloc[0]
            data = json.loads(reg['raw_data'])
            
            c1, c2, c3 = st.columns(3)
            with c1:
                st.download_button("📄 Reporte TXT", f"ID: {sel}\nGC: {data.get('gc','N/A')}", f"rep_{sel}.txt")
            with c2:
                st.download_button("JSON completo", json.dumps(data, indent=2), f"data_{sel}.json")
            with c3:
                csv = pd.DataFrame([{"ID": sel, "GC": data.get('gc')}]).to_csv(index=False)
                st.download_button("CSV resumen", csv, f"met_{sel}.csv")
    else:
        st.info("Aún no hay análisis guardados.")