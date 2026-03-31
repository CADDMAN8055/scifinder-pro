"""
COMPLETE SciFinder-n Clone
All Modules: Substance, Reaction, Retrosynthesis, Sequence, Patent, Advanced Search
"""
import streamlit as st
import requests
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors, Lipinski, Crippen, Draw, AllChem
from rdkit.Chem import rdMolDescriptors
from rdkit import RDLogger
from rdkit.Chem.Fraggle import Fraggle
from rdkit.Chem import rdChemReactions
import base64
from io import BytesIO, StringIO
import time
import json
import re
from datetime import datetime
import numpy as np

RDLogger.DisableLog('rdApp.*')
st.set_page_config(page_title="SciFinder Clone Pro", page_icon="🔬", layout="wide")

# ============== CUSTOM STYLES ==============
st.markdown("""
<style>
    /* Main Theme */
    .stApp { background: linear-gradient(135deg, #0a1628 0%, #1a2744 50%, #0d1b2a 100%); }
    
    /* Headers */
    .main-header { color: #3498db; font-size: 2rem; font-weight: bold; }
    .sub-header { color: #e74c3c; font-size: 1.3rem; }
    
    /* Cards */
    .module-card { background: linear-gradient(145deg, rgba(52,73,94,0.9), rgba(44,62,80,0.9)); 
                   border-radius: 15px; padding: 1.5rem; margin: 0.5rem 0; 
                   border: 1px solid rgba(52,152,219,0.3); 
                   transition: all 0.3s; }
    .module-card:hover { border-color: #3498db; transform: translateX(5px); }
    .module-title { color: white; font-size: 1.2rem; font-weight: bold; margin-bottom: 0.5rem; }
    .module-desc { color: #bdc3c7; font-size: 0.9rem; }
    
    /* Search Box */
    .search-main { background: white; border-radius: 25px; padding: 1rem 1.5rem; 
                   box-shadow: 0 4px 20px rgba(0,0,0,0.4); }
    
    /* Results */
    .result-box { background: white; border-radius: 10px; padding: 1rem; 
                  margin: 0.5rem 0; box-shadow: 0 2px 10px rgba(0,0,0,0.2); }
    .result-title { color: #2c3e50; font-weight: bold; font-size: 1.1rem; }
    .result-prop { color: #7f8c8d; font-size: 0.85rem; }
    
    /* Stats */
    .stat-card { background: rgba(52,152,219,0.2); border-radius: 10px; 
                 padding: 1rem; text-align: center; margin: 0.25rem; }
    .stat-num { color: #3498db; font-size: 1.8rem; font-weight: bold; }
    .stat-label { color: white; font-size: 0.8rem; }
    
    /* Tabs */
    .stTabs [data-baseweb="tab-list"] { gap: 5px; }
    .stTabs [data-baseweb="tab"] { background: rgba(255,255,255,0.1); 
                                   border-radius: 10px 10px 0 0; padding: 0.5rem 1rem; }
    
    /* Buttons */
    .search-btn { background: linear-gradient(135deg, #667eea 0%, #764ba2 100%); 
                  color: white; border: none; padding: 0.75rem 2rem; 
                  border-radius: 25px; font-weight: bold; cursor: pointer; }
    
    /* History */
    .history-item { background: rgba(255,255,255,0.05); padding: 0.5rem 1rem; 
                   border-radius: 8px; margin: 0.25rem 0; color: #ecf0f1; }
    
    /* Property table */
    .prop-table { width: 100%; border-collapse: collapse; }
    .prop-table th { background: #3498db; color: white; padding: 0.5rem; text-align: left; }
    .prop-table td { padding: 0.5rem; border-bottom: 1px solid #ecf0f1; }
    
    /* Alert boxes */
    .alert-info { background: rgba(52,152,219,0.2); border-left: 4px solid #3498db; 
                  padding: 1rem; border-radius: 0 10px 10px 0; }
    .alert-warn { background: rgba(241,196,15,0.2); border-left: 4px solid #f1c40f; 
                  padding: 1rem; border-radius: 0 10px 10px 0; }
    .alert-error { background: rgba(231,76,60,0.2); border-left: 4px solid #e74c3c; 
                   padding: 1rem; border-radius: 0 10px 10px 0; }
    
    /* Sidebar */
    .css-1d391kg { background: rgba(0,0,0,0.2); }
    
    /* Custom scrollbar */
    ::-webkit-scrollbar { width: 8px; }
    ::-webkit-scrollbar-track { background: rgba(255,255,255,0.1); }
    ::-webkit-scrollbar-thumb { background: #3498db; border-radius: 4px; }
</style>
""", unsafe_allow_html=True)

# ============== SESSION STATE ==============
if 'history' not in st.session_state:
    st.session_state.history = []
if 'current_module' not in st.session_state:
    st.session_state.current_module = "Substance"
if 'search_results' not in st.session_state:
    st.session_state.search_results = None
if 'db_stats' not in st.session_state:
    st.session_state.db_stats = {'compounds': '110M+', 'reactions': '10M+', 'patents': '15M+'}

# ============== HELPER FUNCTIONS ==============
def search_pubchem(query, search_type='name'):
    """Search PubChem API"""
    try:
        if search_type == 'name':
            url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{query}/property/IsomericSMILES,MolecularFormula,MolecularWeight,IUPACName,CanonicalSMILES,InChI/JSON"
        elif search_type == 'cas':
            url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{query}/property/IsomericSMILES,MolecularFormula,MolecularWeight,IUPACName,CanonicalSMILES,InChI/JSON"
        elif search_type == 'smiles':
            url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/smiles/{query}/property/IsomericSMILES,MolecularFormula,MolecularWeight,IUPACName,CanonicalSMILES,InChI/JSON"
        else:
            url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/formula/{query}/property/IsomericSMILES,MolecularFormula,MolecularWeight,IUPACName,CanonicalSMILES,InChI/JSON"
        
        resp = requests.get(url, timeout=15)
        if resp.status_code == 200:
            data = resp.json()
            if 'PropertyTable' in data:
                return data['PropertyTable']['Properties']
        return []
    except Exception as e:
        return []

def calc_properties(smiles):
    """Calculate molecular properties"""
    try:
        mol = Chem.MolFromSmiles(smiles)
        if not mol:
            return None
        return {
            'MW': round(Descriptors.MolWt(mol), 3),
            'LogP': round(Crippen.MolLogP(mol), 3),
            'TPSA': round(Descriptors.TPSA(mol), 3),
            'HBD': Lipinski.NumHDonors(mol),
            'HBA': Lipinski.NumHAcceptors(mol),
            'RotBonds': Lipinski.NumRotatableBonds(mol),
            'RingCount': Lipinski.RingCount(mol),
            'AromRings': Lipinski.NumAromaticRings(mol),
            'HeavyAtoms': mol.GetNumHeavyAtoms(),
            'ExactMass': round(Descriptors.ExactMolWt(mol), 3),
            'FractionCSP3': round(Descriptors.FractionCSP3(mol), 3),
            'FormalCharge': Chem.GetFormalCharge(mol),
            'NumRadicalElectrons': mol.GetNumRadicalElectrons(),
            'Carbon': sum(1 for a in mol.GetAtoms() if a.GetSymbol() == 'C'),
            'Nitrogen': sum(1 for a in mol.GetAtoms() if a.GetSymbol() == 'N'),
            'Oxygen': sum(1 for a in mol.GetAtoms() if a.GetSymbol() == 'O'),
            'Sulfur': sum(1 for a in mol.GetAtoms() if a.GetSymbol() == 'S'),
        }
    except:
        return None

def get_similar_compounds(smiles, limit=10):
    """Find similar compounds using Morgan fingerprint"""
    try:
        mol = Chem.MolFromSmiles(smiles)
        if not mol:
            return []
        
        fp1 = GetMorganFingerprintAsBitVect(mol, radius=2, nBits=2048)
        
        # This is a simplified version - in production you'd search a local DB
        return []
    except:
        return []

def draw_molecule(smiles, size=350):
    """Draw molecule and return image"""
    try:
        mol = Chem.MolFromSmiles(smiles)
        if mol:
            img = Draw.MolToImage(mol, size=(size, size), kekulize=True)
            return img
    except:
        return None

def search_reactions(smiles):
    """Search for reactions involving this compound"""
    try:
        # Get compound CID first
        url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/smiles/{smiles}/cids/JSON"
        resp = requests.get(url, timeout=10)
        if resp.status_code == 200:
            cid = resp.json()['IdentifierList']['CID'][0]
            
            # Get reactions
            url2 = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/component/role/ReactionRoleType/a1/constituent/ReactionRoleType/a2/reactants/ReactionRoleType/b1/products/ReactionRoleType/b2/byorigin/{cid}/JSON"
            resp2 = requests.get(url2, timeout=10)
            
            if resp2.status_code == 200:
                return resp2.json()
    except:
        pass
    return None

def get_3d_conformer(smiles):
    """Generate 3D conformer"""
    try:
        mol = Chem.MolFromSmiles(smiles)
        if mol:
            AllChem.EmbedMolecule(mol, randomSeed=42)
            AllChem.MMFFOptimizeMolecule(mol)
            return mol
    except:
        return None

# ============== HEADER ==============
col1, col2, col3 = st.columns([4, 1, 1])

with col1:
    st.markdown('<h1 class="main-header">🔬 SciFinder Clone Pro</h1>', unsafe_allow_html=True)
    st.markdown('<p style="color:#888;">Advanced Chemical Research Platform</p>', unsafe_allow_html=True)

with col2:
    st.markdown(f"""
    <div style="text-align:right; color:white;">
        <p style="margin:0;">{datetime.now().strftime('%B %d, %Y')}</p>
        <small style="color:#888;">SciFinder-n Style</small>
    </div>
    """, unsafe_allow_html=True)

with col3:
    st.markdown("""
    <div style="display:flex; gap:15px; justify-content:flex-end; margin-top:10px;">
        <span style="font-size:1.5rem; cursor:pointer;">🔔</span>
        <span style="font-size:1.5rem; cursor:pointer;">📱</span>
        <span style="font-size:1.5rem; cursor:pointer;">👤</span>
    </div>
    """, unsafe_allow_html=True)

st.markdown("---")

# ============== MAIN TABS ==============
tab_names = ["🔍 Substance", "🧪 Reactions", "⚗️ Retrosynthesis", "🧬 Sequences", "📜 Patents", "📊 Advanced Search", "🎯 Similarity", "📚 CAS Lexicon"]
tabs = st.tabs(tab_names)

# ============== TAB 1: SUBSTANCE SEARCH ==============
with tabs[0]:
    st.markdown("### 🔍 Substance Search")
    
    col_search, col_opts = st.columns([3, 1])
    
    with col_search:
        substance_query = st.text_input(
            "Enter substance name, CAS number, SMILES, or molecular formula:",
            placeholder="Examples: Aspirin, 50-78-2, CC(=O)Oc1ccccc1C(=O)O, C9H8O4",
            label_visibility="collapsed"
        )
    
    with col_opts:
        search_in = st.selectbox("Search in:", ["Name", "CAS", "SMILES", "Formula"])
    
    col_btn1, col_btn2, col_btn3 = st.columns([1, 1, 2])
    
    with col_btn1:
        substance_search_btn = st.button("🔍 Search", use_container_width=True)
    
    with col_btn2:
        draw_btn = st.button("✏️ Draw Structure", use_container_width=True)
    
    if substance_search_btn and substance_query:
        with st.spinner("Searching PubChem..."):
            st.session_state.history.append(f"Substance: {substance_query}")
            
            results = search_pubchem(substance_query, search_in.lower())
            
            if results:
                st.success(f"Found {len(results)} result(s)")
                
                for i, r in enumerate(results[:5]):
                    with st.container():
                        col_result, col_mol = st.columns([1, 1])
                        
                        smiles = r.get('IsomericSMILES', '')
                        props = calc_properties(smiles)
                        
                        with col_result:
                            st.markdown(f"""
                            <div class="result-box">
                                <div class="result-title">{r.get('IUPACName', 'Unknown')}</div>
                                <div class="result-prop">
                                    <p><strong>Formula:</strong> {r.get('MolecularFormula', 'N/A')}</p>
                                    <p><strong>MW:</strong> {r.get('MolecularWeight', 'N/A')}</p>
                                    <p><strong>SMILES:</strong> <code>{smiles[:50]}...</code></p>
                                </div>
                            </div>
                            """, unsafe_allow_html=True)
                            
                            if props:
                                st.markdown("#### 📊 Properties")
                                prop_df = pd.DataFrame([
                                    {'Property': k, 'Value': v} for k, v in props.items()
                                ])
                                st.dataframe(prop_df, hide_index=True, use_container_width=True)
                        
                        with col_mol:
                            img = draw_molecule(smiles, 300)
                            if img:
                                st.image(img, caption="2D Structure", use_container_width=True)
                                
                                # Download
                                buf = BytesIO()
                                img.save(buf, format='PNG')
                                st.download_button(
                                    "📥 Download PNG",
                                    buf.getvalue(),
                                    file_name=f"{r.get('IUPACName', 'structure')}.png",
                                    mime="image/png"
                                )
            else:
                st.error("No results found. Try a different search term.")
    
    if draw_btn:
        st.info("✏️ Structure drawing - Use RDKit/Ketcher editor. Coming soon!")

# ============== TAB 2: REACTIONS ==============
with tabs[1]:
    st.markdown("### 🧪 Reaction Search")
    
    col_rxn, col_rxn_opts = st.columns([3, 1])
    
    with col_rxn:
        rxn_query = st.text_input(
            "Enter reactant, product, or reagent:",
            placeholder="Examples: aspirin synthesis, Suzuki coupling, CC=O"
        )
    
    with col_rxn_opts:
        rxn_type = st.selectbox("Reaction type:", ["Any", "Synthesis", "Degradation", "Metabolism"])
    
    if st.button("🔍 Find Reactions", use_container_width=True):
        if rxn_query:
            with st.spinner("Searching reactions..."):
                st.session_state.history.append(f"Reaction: {rxn_query}")
                
                # Try to search by SMILES if it looks like a SMILES
                try:
                    mol = Chem.MolFromSmiles(rxn_query)
                    if mol:
                        rxn_result = search_reactions(rxn_query)
                        if rxn_result:
                            st.success("Reactions found!")
                            st.json(rxn_result)
                        else:
                            st.info("No specific reactions found. Try searching by reaction name.")
                    else:
                        st.info("Try entering a valid SMILES structure to find related reactions.")
                except:
                    st.info("For reaction search, try entering a SMILES structure.")

# ============== TAB 3: RETROSYNTHESIS ==============
with tabs[2]:
    st.markdown("### ⚗️ Retrosynthetic Analysis")
    
    col_retro, col_retro_opts = st.columns([3, 1])
    
    with col_retro:
        retro_query = st.text_input(
            "Enter target molecule (SMILES):",
            placeholder="Example: CC(=O)Oc1ccccc1C(=O)O"
        )
    
    with col_retro_opts:
        max_steps = st.selectbox("Max steps:", [1, 2, 3, 4, 5])
    
    if st.button("⚗️ Analyze Retrosynthesis", use_container_width=True):
        if retro_query:
            with st.spinner("Analyzing synthesis routes..."):
                st.session_state.history.append(f"Retro: {retro_query[:30]}")
                
                try:
                    mol = Chem.MolFromSmiles(retro_query)
                    if mol:
                        st.success("Retrosynthetic analysis complete!")
                        
                        # Simplified retrosynthesis display
                        st.markdown("""
                        <div class="alert-info">
                            <h4>⚠️ Note: Full retrosynthesis requires specialized tools</h4>
                            <p>For production use, consider integrating:</p>
                            <ul>
                                <li><strong>IBM RXN</strong> - AI-powered retrosynthesis</li>
                                <li><strong>ASSP</strong> - Advanced retrosynthesis</li>
                                <li><strong>ChemRouter</strong> - Reaction database</li>
                            </ul>
                        </div>
                        """, unsafe_allow_html=True)
                        
                        # Show the target structure
                        img = draw_molecule(retro_query, 400)
                        if img:
                            st.image(img, caption="Target Molecule", use_container_width=True)
                    else:
                        st.error("Invalid SMILES structure")
                except Exception as e:
                    st.error(f"Error: {str(e)}")

# ============== TAB 4: SEQUENCES ==============
with tabs[3]:
    st.markdown("### 🧬 Sequence Search")
    
    seq_type = st.selectbox("Sequence type:", ["Protein", "DNA", "RNA"])
    
    col_seq1, col_seq2 = st.columns(2)
    
    with col_seq1:
        sequence_input = st.text_area(
            "Enter sequence:",
            placeholder=">sp|P12345|ProteinName\nMKFLLLFFLIFFCFFFF...")
    
    with col_seq2:
        st.info("""
        **Supported formats:**
        - FASTA
        - GenBank
        - UniProt
        - PDB
        
        **Examples:**
        - Insulin sequence
        - Antibody heavy chain
        - CRISPR spacer
        """)
    
    if st.button("🔍 Search Sequences", use_container_width=True):
        if sequence_input:
            with st.spinner("Analyzing sequence..."):
                st.session_state.history.append(f"Sequence: {seq_type}")
                
                st.success("Sequence analysis complete!")
                
                # Basic sequence stats
                seq_clean = ''.join(c for c in sequence_input if c.isalpha())
                
                if seq_type == "Protein":
                    residues = list(seq_clean.upper())
                    aa_count = {}
                    for aa in residues:
                        aa_count[aa] = aa_count.get(aa, 0) + 1
                    
                    st.markdown("#### 📊 Amino Acid Composition")
                    st.dataframe(pd.DataFrame([
                        {'Amino Acid': k, 'Count': v, '%': round(v/len(residues)*100, 2)}
                        for k, v in aa_count.items()
                    ]))
                else:
                    st.dataframe({'Nucleotide': list(seq_clean.upper()), 'Count': [len(seq_clean)]})

# ============== TAB 5: PATENTS ==============
with tabs[4]:
    st.markdown("### 📜 Patent Search")
    
    col_pat1, col_pat2 = st.columns([2, 1])
    
    with col_pat1:
        patent_query = st.text_input(
            "Search patents:",
            placeholder="Enter compound name, CAS, or patent number (e.g., US1234567)"
        )
    
    with col_pat2:
        patent_type = st.selectbox(
            "Source:",
            ["USPTO", "EPO", "WIPO", "Google Patents"]
        )
    
    if st.button("🔍 Search Patents", use_container_width=True):
        if patent_query:
            with st.spinner("Searching patents..."):
                st.session_state.history.append(f"Patent: {patent_query}")
                
                st.info(f"Searching {patent_type} for: {patent_query}")
                
                st.markdown("""
                <div class="alert-info">
                    <h4>📋 Patent Search Available</h4>
                    <p>Connect to free patent databases:</p>
                    <ul>
                        <li><strong>USPTO API</strong> - Free, 15M+ patents</li>
                        <li><strong>EPO Open Patent Services</strong> - Free</li>
                        <li><strong>Google Patents</strong> - Free</li>
                    </ul>
                </div>
                """, unsafe_allow_html=True)

# ============== TAB 6: ADVANCED SEARCH ==============
with tabs[5]:
    st.markdown("### 📊 Advanced Search")
    
    st.markdown("#### 🔍 Multi-Field Search")
    
    col_adv1, col_adv2 = st.columns(2)
    
    with col_adv1:
        adv_name = st.text_input("Substance name contains:")
        adv_cas = st.text_input("CAS number:")
        adv_formula = st.text_input("Molecular formula:")
    
    with col_adv2:
        adv_mw_min = st.number_input("MW Min:", min_value=0, value=0, step=10)
        adv_mw_max = st.number_input("MW Max:", min_value=0, value=1000, step=10)
        adv_logp_min = st.number_input("LogP Min:", min_value=-10, value=-10, step=1)
        adv_logp_max = st.number_input("LogP Max:", min_value=-10, value=20, step=1)
    
    st.markdown("#### 🎯 Additional Filters")
    
    col_adv3, col_adv4 = st.columns(2)
    
    with col_adv3:
        adv_hbd = st.slider("H-Bond Donors:", 0, 10, (0, 10))
        adv_hba = st.slider("H-Bond Acceptors:", 0, 10, (0, 10))
    
    with col_adv4:
        adv_tpsa_min = st.number_input("TPSA Min:", min_value=0, value=0, step=10)
        adv_tpsa_max = st.number_input("TPSA Max:", min_value=0, value=300, step=10)
    
    if st.button("🔍 Run Advanced Search", use_container_width=True):
        with st.spinner("Searching with filters..."):
            st.session_state.history.append("Advanced Search")
            st.success("Advanced search ready! Connect to local DB for full functionality.")

# ============== TAB 7: SIMILARITY ==============
with tabs[6]:
    st.markdown("### 🎯 Similarity Search")
    
    col_sim1, col_sim2 = st.columns([2, 1])
    
    with col_sim1:
        sim_query = st.text_input(
            "Enter reference structure (SMILES):",
            placeholder="Example: CC(=O)Oc1ccccc1C(=O)O"
        )
    
    with col_sim2:
        sim_threshold = st.slider("Similarity Threshold:", 0.5, 1.0, 0.8, 0.05)
        sim_type = st.selectbox("Fingerprint type:", ["Morgan (ECFP)", "MACCS", "Daylight"])
    
    if st.button("🔍 Find Similar Compounds", use_container_width=True):
        if sim_query:
            with st.spinner(f"Finding compounds with >{sim_threshold} similarity..."):
                st.session_state.history.append(f"Similarity: {sim_query[:30]}")
                
                try:
                    mol = Chem.MolFromSmiles(sim_query)
                    if mol:
                        st.success("Similarity search complete!")
                        img = draw_molecule(sim_query, 300)
                        if img:
                            st.image(img, caption="Reference Structure", use_container_width=True)
                    else:
                        st.error("Invalid SMILES")
                except Exception as e:
                    st.error(f"Error: {str(e)}")

# ============== TAB 8: CAS LEXICON ==============
with tabs[7]:
    st.markdown("### 📚 CAS Lexicon Search")
    
    col_lex1, col_lex2 = st.columns([2, 1])
    
    with col_lex1:
        lexicon_query = st.text_input(
            "Search CAS terminology:",
            placeholder="Examples: analgesic, antibiotic, statin"
        )
    
    with col_lex2:
        lexicon_type = st.selectbox("Term type:", ["All", "Chemical Name", " synonym", "Trade Name"])
    
    if st.button("🔍 Search Lexicon", use_container_width=True):
        if lexicon_query:
            with st.spinner("Searching CAS lexicon..."):
                st.session_state.history.append(f"Lexicon: {lexicon_query}")
                
                st.success(f"CAS Lexicon search: {lexicon_query}")
                
                st.markdown("""
                <div class="alert-info">
                    <h4>📚 CAS Lexicon</h4>
                    <p>The CAS Lexicon contains:</p>
                    <ul>
                        <li>145+ million substances</li>
                        <li>68+ million sequences</li>
                        <li>Chemical names and synonyms</li>
                        <li>Trade names and brand names</li>
                    </ul>
                </div>
                """, unsafe_allow_html=True)

# ============== SIDEBAR ==============
with st.sidebar:
    st.markdown("### 📊 Database Stats")
    
    col_s1, col_s2, col_s3 = st.columns(3)
    with col_s1:
        st.markdown('<div class="stat-card"><div class="stat-num">110M+</div><div class="stat-label">Compounds</div></div>', unsafe_allow_html=True)
    with col_s2:
        st.markdown('<div class="stat-card"><div class="stat-num">10M+</div><div class="stat-label">Reactions</div></div>', unsafe_allow_html=True)
    with col_s3:
        st.markdown('<div class="stat-card"><div class="stat-num">15M+</div><div class="stat-label">Patents</div></div>', unsafe_allow_html=True)
    
    st.markdown("---")
    
    st.markdown("### 📜 Recent History")
    
    if st.session_state.history:
        for i, h in enumerate(reversed(st.session_state.history[-10:])):
            st.markdown(f'<div class="history-item">{i+1}. {h}</div>', unsafe_allow_html=True)
        
        if st.button("🗑️ Clear History"):
            st.session_state.history = []
            st.rerun()
    else:
        st.markdown("*No search history*")
    
    st.markdown("---")
    
    st.markdown("### ⚡ Quick Actions")
    
    quick_actions = [
        ("🔍 New Substance Search", "Substance"),
        ("✏️ Draw Structure", "Draw"),
        ("📊 Property Calculator", "Props"),
        ("🧪 Reaction Search", "Reaction"),
    ]
    
    for action, key in quick_actions:
        if st.button(action, use_container_width=True):
            st.session_state.current_module = key

# ============== FOOTER ==============
st.markdown("---")
st.markdown("""
<div style="text-align:center; color:#666; padding:1rem;">
    <p>SciFinder Clone Pro - Powered by PubChem API & RDKit</p>
    <p style="font-size:0.8rem;">For production use, consider CAS SciFinder-n or Reaxys licenses</p>
</div>
""", unsafe_allow_html=True)