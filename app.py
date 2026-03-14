import sys
import json
from PyQt6.QtWidgets import (QApplication, QMainWindow, QTabWidget, QVBoxLayout, 
                            QWidget, QLabel, QPushButton, QFileDialog, QTextEdit,
                            QMessageBox, QHBoxLayout, QComboBox, QTableWidget,
                            QTableWidgetItem, QSplitter, QFormLayout, QLineEdit,
                            QGroupBox, QFrame)
from PyQt6.QtCore import Qt, QUrl
from PyQt6.QtGui import QFont, QColor, QPalette
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqUtils import gc_fraction
import py3Dmol
from io import StringIO
import re
import numpy as np
import os
import requests

try:
    from PyQt6.QtWebEngineWidgets import QWebEngineView
    from PyQt6.QtWebEngineCore import QWebEngineSettings
    _WEBENGINE_AVAILABLE = True
    _WEBENGINE_ERROR = None
except Exception as e:
    QWebEngineView = None
    QWebEngineSettings = None
    _WEBENGINE_AVAILABLE = False
    _WEBENGINE_ERROR = str(e)
    # Print error for debugging
    print(f"PyQt6-WebEngine import failed: {e}")

class DNAAnalyzer(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("🧬 DNA Sequence Analyzer - BioGenetics Tool")
        self.setGeometry(100, 100, 1200, 900)
        
        # Apply modern stylesheet
        self.apply_styles()
        
        # Initialize the main widget and layout
        self.main_widget = QWidget()
        self.setCentralWidget(self.main_widget)
        self.layout = QVBoxLayout(self.main_widget)
        self.layout.setContentsMargins(10, 10, 10, 10)
        self.layout.setSpacing(10)
        
        # Create tab widget with custom styling
        self.tabs = QTabWidget()
        self.tabs.setFont(QFont("Segoe UI", 10))
        self.layout.addWidget(self.tabs)
        
        # Add tabs
        self.setup_single_sequence_tab()
        self.setup_comparison_tab()
        self.setup_3d_viewer_tab()
        
        # Status bar
        self.statusBar().showMessage("Ready")
    
    def apply_styles(self):
        """Apply modern genetic-themed stylesheet"""
        self.setStyleSheet("""
            /* Main Window */
            QMainWindow {
                background-color: #f5f7fa;
            }
            
            /* Tab Widget */
            QTabWidget::pane {
                border: 1px solid #d0d7de;
                background-color: #ffffff;
                border-radius: 6px;
            }
            
            QTabBar::tab {
                background-color: #e8f0f5;
                color: #2c3e50;
                padding: 10px 20px;
                margin-right: 2px;
                border-top-left-radius: 6px;
                border-top-right-radius: 6px;
                font-weight: 500;
                font-size: 11pt;
            }
            
            QTabBar::tab:selected {
                background-color: #4a90e2;
                color: #ffffff;
                font-weight: 600;
            }
            
            QTabBar::tab:hover {
                background-color: #6ba3e8;
                color: #ffffff;
            }
            
            /* Buttons */
            QPushButton {
                background-color: #4a90e2;
                color: #ffffff;
                border: none;
                padding: 10px 20px;
                border-radius: 6px;
                font-weight: 500;
                font-size: 10pt;
                min-height: 35px;
            }
            
            QPushButton:hover {
                background-color: #357abd;
            }
            
            QPushButton:pressed {
                background-color: #2a6ba0;
            }
            
            QPushButton:disabled {
                background-color: #b0c4de;
                color: #7a8a9a;
            }
            
            /* Special button styles */
            QPushButton[class="primary"] {
                background-color: #27ae60;
                font-weight: 600;
            }
            
            QPushButton[class="primary"]:hover {
                background-color: #229954;
            }
            
            QPushButton[class="secondary"] {
                background-color: #95a5a6;
            }
            
            QPushButton[class="secondary"]:hover {
                background-color: #7f8c8d;
            }
            
            /* Text Edit */
            QTextEdit {
                background-color: #ffffff;
                border: 2px solid #d0d7de;
                border-radius: 6px;
                padding: 8px;
                font-family: 'Consolas', 'Monaco', 'Courier New', monospace;
                font-size: 10pt;
                color: #2c3e50;
            }
            
            QTextEdit:focus {
                border: 2px solid #4a90e2;
            }
            
            QTextEdit[readOnly="true"] {
                background-color: #f8f9fa;
                color: #495057;
            }
            
            /* Line Edit */
            QLineEdit {
                background-color: #ffffff;
                border: 2px solid #d0d7de;
                border-radius: 6px;
                padding: 8px 12px;
                font-size: 10pt;
                color: #2c3e50;
            }
            
            QLineEdit:focus {
                border: 2px solid #4a90e2;
            }
            
            /* Labels */
            QLabel {
                color: #2c3e50;
                font-size: 10pt;
            }
            
            QLabel[class="title"] {
                font-size: 14pt;
                font-weight: 600;
                color: #1a5490;
                padding: 5px 0px;
            }
            
            QLabel[class="subtitle"] {
                font-size: 11pt;
                font-weight: 500;
                color: #4a90e2;
                padding: 3px 0px;
            }
            
            /* Group Box */
            QGroupBox {
                border: 2px solid #d0d7de;
                border-radius: 6px;
                margin-top: 10px;
                padding-top: 15px;
                font-weight: 600;
                color: #2c3e50;
                background-color: #ffffff;
            }
            
            QGroupBox::title {
                subcontrol-origin: margin;
                left: 10px;
                padding: 0px 8px;
                color: #4a90e2;
            }
            
            /* Frame */
            QFrame {
                border: none;
                background-color: transparent;
            }
            
            QFrame[class="separator"] {
                background-color: #d0d7de;
                max-height: 1px;
                min-height: 1px;
            }
            
            /* Status Bar */
            QStatusBar {
                background-color: #e8f0f5;
                color: #2c3e50;
                border-top: 1px solid #d0d7de;
            }
        """)
    
    def setup_single_sequence_tab(self):
        """Set up the single sequence analysis tab"""
        tab = QWidget()
        layout = QVBoxLayout(tab)
        layout.setContentsMargins(15, 15, 15, 15)
        layout.setSpacing(15)
        
        # Title
        title_label = QLabel("🧬 Single Sequence Analysis")
        title_label.setProperty("class", "title")
        layout.addWidget(title_label)
        
        # Input section with group box
        input_group = QGroupBox("📝 DNA Sequence Input")
        input_layout = QVBoxLayout(input_group)
        input_layout.setSpacing(10)
        
        input_row = QHBoxLayout()
        self.sequence_input = QTextEdit()
        self.sequence_input.setPlaceholderText("Paste FASTA sequence here or load from file...\n\nExample:\n>sequence_name\nATGCGATCGATCGATCG...")
        self.sequence_input.setMinimumHeight(150)
        self.sequence_input.setFont(QFont("Consolas", 10))
        input_row.addWidget(self.sequence_input)
        
        button_layout = QVBoxLayout()
        button_layout.setSpacing(10)
        
        load_btn = QPushButton("📂 Load FASTA File")
        load_btn.setProperty("class", "secondary")
        load_btn.clicked.connect(self.load_fasta_file)
        
        analyze_btn = QPushButton("🔬 Analyze Sequence")
        analyze_btn.setProperty("class", "primary")
        analyze_btn.clicked.connect(self.analyze_sequence)
        
        button_layout.addWidget(load_btn)
        button_layout.addWidget(analyze_btn)
        button_layout.addStretch()
        
        input_row.addLayout(button_layout)
        input_layout.addLayout(input_row)
        
        # Results area with group box
        results_group = QGroupBox("📊 Analysis Results")
        results_layout = QVBoxLayout(results_group)
        
        results_tabs = QTabWidget()
        results_tabs.setFont(QFont("Segoe UI", 9))
        
        # Basic stats tab
        self.stats_text = QTextEdit()
        self.stats_text.setReadOnly(True)
        self.stats_text.setFont(QFont("Segoe UI", 10))
        results_tabs.addTab(self.stats_text, "📈 Statistics")

        # Reverse complement tab
        self.revcomp_text = QTextEdit()
        self.revcomp_text.setReadOnly(True)
        self.revcomp_text.setFont(QFont("Consolas", 10))
        results_tabs.addTab(self.revcomp_text, "🔄 Reverse Complement")

        # Codon analysis tab
        self.codon_text = QTextEdit()
        self.codon_text.setReadOnly(True)
        self.codon_text.setFont(QFont("Consolas", 10))
        results_tabs.addTab(self.codon_text, "🧪 Codon Analysis")
        
        # ORF tab
        self.orf_text = QTextEdit()
        self.orf_text.setReadOnly(True)
        self.orf_text.setFont(QFont("Consolas", 10))
        results_tabs.addTab(self.orf_text, "📖 ORF Analysis")
        
        # Protein tab
        protein_widget = QWidget()
        protein_layout = QVBoxLayout(protein_widget)
        protein_layout.setSpacing(10)
        
        self.protein_text = QTextEdit()
        self.protein_text.setReadOnly(True)
        self.protein_text.setFont(QFont("Consolas", 10))
        protein_layout.addWidget(self.protein_text)
        
        # Button to visualize protein in 3D
        view_3d_btn = QPushButton("🌐 View Protein in 3D")
        view_3d_btn.setProperty("class", "primary")
        view_3d_btn.clicked.connect(self.view_protein_from_sequence)
        protein_layout.addWidget(view_3d_btn)
        
        results_tabs.addTab(protein_widget, "🧬 Protein Translation")
        
        results_layout.addWidget(results_tabs)
        
        # Add widgets to main layout
        layout.addWidget(input_group)
        layout.addWidget(results_group, 1)
        
        # Store current sequence for 3D visualization
        self._current_analyzed_sequence = None
        
        self.tabs.addTab(tab, "🔬 Single Analysis")
    
    def setup_comparison_tab(self):
        """Set up the sequence comparison tab"""
        tab = QWidget()
        layout = QVBoxLayout(tab)
        layout.setContentsMargins(15, 15, 15, 15)
        layout.setSpacing(15)
        
        # Title
        title_label = QLabel("🔬 Sequence Comparison & Mutation Detection")
        title_label.setProperty("class", "title")
        layout.addWidget(title_label)
        
        # Input section with group box
        input_group = QGroupBox("📝 Input Sequences")
        input_layout = QVBoxLayout(input_group)
        input_layout.setSpacing(15)
        
        sequences_row = QHBoxLayout()
        sequences_row.setSpacing(15)
        
        # Sequence 1
        seq1_group = QGroupBox("Reference Sequence")
        seq1_layout = QVBoxLayout(seq1_group)
        seq1_layout.setSpacing(8)
        
        seq1_label = QLabel("Reference (Wild Type)")
        seq1_label.setProperty("class", "subtitle")
        seq1_layout.addWidget(seq1_label)
        
        self.seq1_input = QTextEdit()
        self.seq1_input.setPlaceholderText("Paste reference sequence here...")
        self.seq1_input.setMinimumHeight(120)
        self.seq1_input.setFont(QFont("Consolas", 10))
        seq1_layout.addWidget(self.seq1_input)
        
        seq1_btn = QPushButton("📂 Load FASTA 1")
        seq1_btn.setProperty("class", "secondary")
        seq1_btn.clicked.connect(lambda: self.load_fasta_file(self.seq1_input))
        seq1_layout.addWidget(seq1_btn)
        
        # Sequence 2
        seq2_group = QGroupBox("Query Sequence")
        seq2_layout = QVBoxLayout(seq2_group)
        seq2_layout.setSpacing(8)
        
        seq2_label = QLabel("Query (Mutant)")
        seq2_label.setProperty("class", "subtitle")
        seq2_layout.addWidget(seq2_label)
        
        self.seq2_input = QTextEdit()
        self.seq2_input.setPlaceholderText("Paste query sequence here...")
        self.seq2_input.setMinimumHeight(120)
        self.seq2_input.setFont(QFont("Consolas", 10))
        seq2_layout.addWidget(self.seq2_input)
        
        seq2_btn = QPushButton("📂 Load FASTA 2")
        seq2_btn.setProperty("class", "secondary")
        seq2_btn.clicked.connect(lambda: self.load_fasta_file(self.seq2_input))
        seq2_layout.addWidget(seq2_btn)
        
        sequences_row.addWidget(seq1_group, 1)
        sequences_row.addWidget(seq2_group, 1)
        input_layout.addLayout(sequences_row)
        
        # Compare button
        compare_btn = QPushButton("🔍 Compare Sequences & Detect Mutations")
        compare_btn.setProperty("class", "primary")
        compare_btn.setMinimumHeight(45)
        compare_btn.clicked.connect(self.compare_sequences)
        input_layout.addWidget(compare_btn)
        
        # Results area with group box
        results_group = QGroupBox("📊 Comparison Results")
        results_layout = QVBoxLayout(results_group)
        
        self.comparison_tabs = QTabWidget()
        self.comparison_tabs.setFont(QFont("Segoe UI", 9))

        self.comparison_results = QTextEdit()
        self.comparison_results.setReadOnly(True)
        self.comparison_results.setFont(QFont("Segoe UI", 10))
        self.comparison_tabs.addTab(self.comparison_results, "📋 Mutation Report")

        self.dna_alignment_text = QTextEdit()
        self.dna_alignment_text.setReadOnly(True)
        self.dna_alignment_text.setFont(QFont("Consolas", 9))
        self.comparison_tabs.addTab(self.dna_alignment_text, "🧬 DNA Alignment")

        self.protein_alignment_text = QTextEdit()
        self.protein_alignment_text.setReadOnly(True)
        self.protein_alignment_text.setFont(QFont("Consolas", 9))
        self.comparison_tabs.addTab(self.protein_alignment_text, "🧪 Protein Comparison")
        
        results_layout.addWidget(self.comparison_tabs)
        
        # Add widgets to main layout
        layout.addWidget(input_group)
        layout.addWidget(results_group, 1)
        
        self.tabs.addTab(tab, "🔍 Comparison")

    def setup_3d_viewer_tab(self):
        tab = QWidget()
        layout = QVBoxLayout(tab)
        layout.setContentsMargins(15, 15, 15, 15)
        layout.setSpacing(15)
        
        # Title
        title_label = QLabel("🌐 3D Protein Structure Viewer")
        title_label.setProperty("class", "title")
        layout.addWidget(title_label)

        # Controls with group box
        controls_group = QGroupBox("🔧 Structure Loading")
        controls_layout = QVBoxLayout(controls_group)
        controls_layout.setSpacing(12)
        
        # PDB section
        pdb_section = QHBoxLayout()
        pdb_section.setSpacing(10)
        
        pdb_label = QLabel("PDB ID:")
        pdb_label.setProperty("class", "subtitle")
        pdb_label.setMinimumWidth(80)
        
        self.pdb_id_input = QLineEdit()
        self.pdb_id_input.setPlaceholderText("Enter PDB ID (e.g., 1CRN, 1A2B)")

        fetch_btn = QPushButton("🌐 Fetch PDB")
        fetch_btn.clicked.connect(self.fetch_pdb_by_id)

        load_btn = QPushButton("📂 Load PDB File")
        load_btn.setProperty("class", "secondary")
        load_btn.clicked.connect(self.load_pdb_file)
        
        pdb_section.addWidget(pdb_label)
        pdb_section.addWidget(self.pdb_id_input, 2)
        pdb_section.addWidget(fetch_btn)
        pdb_section.addWidget(load_btn)
        pdb_section.addStretch()
        
        controls_layout.addLayout(pdb_section)
        
        # Separator
        separator = QFrame()
        separator.setProperty("class", "separator")
        controls_layout.addWidget(separator)
        
        # Protein sequence section
        protein_section = QHBoxLayout()
        protein_section.setSpacing(10)
        
        protein_label = QLabel("Protein:")
        protein_label.setProperty("class", "subtitle")
        protein_label.setMinimumWidth(80)
        
        self.protein_seq_input = QLineEdit()
        self.protein_seq_input.setPlaceholderText("Enter protein sequence (e.g., MKTAYIAKQR...)")
        
        alphafold_btn = QPushButton("🧬 Fetch AlphaFold")
        alphafold_btn.setProperty("class", "primary")
        alphafold_btn.clicked.connect(self.fetch_alphafold_structure)
        
        self.render_btn = QPushButton("🎨 Render Structure")
        self.render_btn.setProperty("class", "primary")
        self.render_btn.clicked.connect(self.render_current_pdb)
        
        protein_section.addWidget(protein_label)
        protein_section.addWidget(self.protein_seq_input, 2)
        protein_section.addWidget(alphafold_btn)
        protein_section.addWidget(self.render_btn)
        protein_section.addStretch()
        
        controls_layout.addLayout(protein_section)

        layout.addWidget(controls_group)

        self._current_pdb_text = ""
        self._html_file_path = None

        if _WEBENGINE_AVAILABLE:
            self.viewer = QWebEngineView()
            # Configure the viewer to allow external resources
            settings = self.viewer.settings()
            settings.setAttribute(QWebEngineSettings.WebAttribute.LocalContentCanAccessRemoteUrls, True)
            settings.setAttribute(QWebEngineSettings.WebAttribute.LocalContentCanAccessFileUrls, True)
            settings.setAttribute(QWebEngineSettings.WebAttribute.JavascriptEnabled, True)
            settings.setAttribute(QWebEngineSettings.WebAttribute.LocalStorageEnabled, True)
            # Set initial message using a file URL
            import tempfile
            temp_dir = tempfile.gettempdir()
            initial_html = os.path.join(temp_dir, "pdb_viewer_initial.html")
            with open(initial_html, 'w', encoding='utf-8') as f:
                f.write("""
                <!DOCTYPE html>
                <html>
                <head><meta charset="utf-8"></head>
                <body style="display: flex; justify-content: center; align-items: center; height: 100vh; font-family: Arial; margin: 0;">
                    <h2 style="color: #666;">3D Protein Viewer<br><small>Enter a PDB ID and click Fetch PDB to view molecule</small></h2>
                </body>
                </html>
                """)
            initial_url = QUrl.fromLocalFile(initial_html)
            self.viewer.setUrl(initial_url)
            layout.addWidget(self.viewer, 1)
        else:
            # Create a widget with instructions and a button to open in browser
            fallback_widget = QWidget()
            fallback_layout = QVBoxLayout(fallback_widget)
            
            error_msg = "PyQt6-WebEngine is not available, so the 3D viewer cannot be embedded.\n"
            error_msg += "To fix this, run: pip install PyQt6-WebEngine\n"
            error_msg += "Then restart the application.\n\n"
            error_msg += "For now, you can view the molecule by clicking 'Open in Browser' after fetching a PDB."
            if _WEBENGINE_ERROR:
                error_msg += f"\n\nError: {_WEBENGINE_ERROR}"
            
            info_label = QLabel(error_msg)
            info_label.setWordWrap(True)
            info_label.setAlignment(Qt.AlignmentFlag.AlignCenter)
            
            self.open_browser_btn = QPushButton("Open in Browser")
            self.open_browser_btn.clicked.connect(self.open_html_in_browser)
            self.open_browser_btn.setEnabled(False)
            
            self.viewer = QTextEdit()
            self.viewer.setReadOnly(True)
            self.viewer.setPlaceholderText("Fetch or load a PDB file to generate HTML...")
            
            fallback_layout.addWidget(info_label)
            fallback_layout.addWidget(self.open_browser_btn)
            fallback_layout.addWidget(self.viewer, 1)
            
            layout.addWidget(fallback_widget, 1)

        self.tabs.addTab(tab, "3D Protein Viewer")

    def fetch_pdb_by_id(self):
        pdb_id = self.pdb_id_input.text().strip()
        if not pdb_id:
            QMessageBox.warning(self, "Warning", "Please enter a PDB ID.")
            return

        url = f"https://files.rcsb.org/download/{pdb_id.upper()}.pdb"
        try:
            resp = requests.get(url, timeout=20)
            if resp.status_code != 200 or not resp.text.strip():
                QMessageBox.warning(self, "Not Found", f"Unable to fetch PDB '{pdb_id}'.")
                return
            self._current_pdb_text = resp.text
            self.statusBar().showMessage(f"Fetched {pdb_id.upper()} ({len(self._current_pdb_text)} chars)")
            self.render_current_pdb()
        except Exception as e:
            QMessageBox.critical(self, "Error", f"Failed to fetch PDB: {str(e)}")

    def load_pdb_file(self):
        file_name, _ = QFileDialog.getOpenFileName(
            self, "Open PDB File", "", "PDB Files (*.pdb *.ent);;All Files (*)"
        )
        if not file_name:
            return
        try:
            with open(file_name, "r") as f:
                self._current_pdb_text = f.read()
            self.statusBar().showMessage(f"Loaded {file_name}")
            self.render_current_pdb()
        except Exception as e:
            QMessageBox.critical(self, "Error", f"Failed to load PDB file: {str(e)}")

    def render_current_pdb(self):
        if not self._current_pdb_text.strip():
            QMessageBox.warning(self, "Warning", "No PDB content loaded. Fetch or load a PDB first.")
            return

        try:
            html = self.build_3dmol_html(self._current_pdb_text)
            # Always create a temporary HTML file
            import tempfile
            temp_dir = tempfile.gettempdir()
            html_file = os.path.join(temp_dir, "pdb_viewer.html")
            
            with open(html_file, 'w', encoding='utf-8') as f:
                f.write(html)
            
            self._html_file_path = html_file  # Store for browser opening
            
            if _WEBENGINE_AVAILABLE:
                # Load the HTML file using file:// URL
                file_url = QUrl.fromLocalFile(html_file)
                self.viewer.setUrl(file_url)
                self.statusBar().showMessage("Rendering 3D molecule...")
            else:
                # Show HTML code and enable browser button
                self.viewer.setPlainText(html)
                if hasattr(self, 'open_browser_btn'):
                    self.open_browser_btn.setEnabled(True)
                self.statusBar().showMessage(f"HTML generated. Click 'Open in Browser' to view 3D molecule.")
        except Exception as e:
            QMessageBox.critical(self, "Error", f"Failed to render 3D view: {str(e)}")
    
    def open_html_in_browser(self):
        """Open the generated HTML file in the default web browser"""
        if hasattr(self, '_html_file_path') and self._html_file_path:
            import webbrowser
            file_url = f"file:///{self._html_file_path.replace(os.sep, '/')}"
            webbrowser.open(file_url)
            self.statusBar().showMessage("Opening HTML in browser...")
        else:
            QMessageBox.warning(self, "Warning", "No HTML file generated yet. Fetch or load a PDB first.")
    
    def view_protein_from_sequence(self):
        """Extract protein from analyzed sequence and switch to 3D viewer tab"""
        if not self._current_analyzed_sequence:
            QMessageBox.warning(self, "Warning", "Please analyze a sequence first.")
            return
        
        try:
            # Get the longest ORF protein
            orfs = self.find_orfs_all_frames(self._current_analyzed_sequence, include_reverse=True)
            if not orfs:
                # Fallback to direct translation
                protein = str(Seq(self._current_analyzed_sequence).translate(to_stop=True))
                if not protein:
                    QMessageBox.warning(self, "Warning", "No protein sequence could be extracted from the analyzed sequence.")
                    return
            else:
                protein = orfs[0]["protein"]
            
            # Remove stop codons and clean the sequence
            protein = protein.replace('*', '').strip()
            if not protein:
                QMessageBox.warning(self, "Warning", "No valid protein sequence found.")
                return
            
            # Switch to 3D viewer tab and set the protein sequence
            self.tabs.setCurrentIndex(2)  # 3D viewer is the 3rd tab (index 2)
            self.protein_seq_input.setText(protein)
            self.statusBar().showMessage(f"Extracted protein sequence ({len(protein)} aa). Use 'Fetch AlphaFold' to view 3D structure.")
            
        except Exception as e:
            QMessageBox.critical(self, "Error", f"Failed to extract protein: {str(e)}")
    
    def fetch_alphafold_structure(self):
        """Fetch 3D structure from AlphaFold DB using protein sequence"""
        protein_seq = self.protein_seq_input.text().strip().upper()
        
        if not protein_seq:
            QMessageBox.warning(self, "Warning", "Please enter a protein sequence.")
            return
        
        # Clean the sequence (remove spaces, numbers, etc.)
        protein_seq = ''.join(c for c in protein_seq if c.isalpha())
        
        if not protein_seq:
            QMessageBox.warning(self, "Warning", "Invalid protein sequence.")
            return
        
        try:
            # Step 1: Try to search PDB by sequence using RCSB PDB API
            self.statusBar().showMessage("Searching for structure in PDB...")
            
            search_url = "https://search.rcsb.org/rcsbsearch/v2/query"
            query = {
                "query": {
                    "type": "terminal",
                    "service": "sequence",
                    "parameters": {
                        "evalue_cutoff": 1,
                        "identity_cutoff": 0.9,
                        "target": "pdb_protein_sequence",
                        "value": protein_seq
                    }
                },
                "return_type": "entry",
                "request_options": {
                    "results_verbosity": "compact",
                    "paginate": {"start": 0, "rows": 1}
                }
            }
            
            response = requests.post(search_url, json=query, timeout=30)
            
            if response.status_code == 200:
                results = response.json()
                total = results.get("total_count", 0)
                result_set = results.get("result_set")
                if total and isinstance(result_set, list) and len(result_set) > 0:
                    first = result_set[0]
                    if isinstance(first, str):
                        pdb_id = first
                    elif isinstance(first, dict):
                        pdb_id = first.get("identifier") or first.get("id")
                    else:
                        pdb_id = None
                    if pdb_id:
                        self.pdb_id_input.setText(pdb_id)
                        self.statusBar().showMessage(f"Found matching PDB structure: {pdb_id}. Fetching...")
                        self.fetch_pdb_by_id()
                        return
            
            # Step 2: Try to find UniProt ID via sequence search
            self.statusBar().showMessage("No PDB match. Searching UniProt for AlphaFold structure...")
            
            # UniProt sequence search API
            uniprot_search_url = "https://rest.uniprot.org/uniprotkb/search"
            uniprot_params = {
                "query": f"sequence:{protein_seq}",
                "format": "json",
                "size": 1,
                "fields": "accession,id,sequence"
            }
            
            uniprot_response = requests.get(uniprot_search_url, params=uniprot_params, timeout=30)
            
            if uniprot_response.status_code == 200:
                uniprot_data = uniprot_response.json()
                uniprot_results = uniprot_data.get("results")
                if uniprot_results and len(uniprot_results) > 0:
                    first_result = uniprot_results[0]
                    if isinstance(first_result, dict):
                        uniprot_id = first_result.get("primaryAccession") or first_result.get("accession")
                    else:
                        uniprot_id = None
                    if uniprot_id:
                        self.statusBar().showMessage(f"Found UniProt ID: {uniprot_id}. Fetching from AlphaFold DB...")
                        
                        # Try to fetch from AlphaFold DB
                        # AlphaFold DB structure URL format: https://alphafold.ebi.ac.uk/files/AF-{uniprot_id}-F1-model_v4.pdb
                        alphafold_url = f"https://alphafold.ebi.ac.uk/files/AF-{uniprot_id}-F1-model_v4.pdb"
                        
                        alphafold_response = requests.get(alphafold_url, timeout=30)
                        
                        if alphafold_response.status_code == 200 and alphafold_response.text.strip():
                            self._current_pdb_text = alphafold_response.text
                            self.statusBar().showMessage(f"Fetched AlphaFold structure for {uniprot_id}")
                            self.render_current_pdb()
                            return
                        else:
                            # Try alternative version (v3)
                            alphafold_url_v3 = f"https://alphafold.ebi.ac.uk/files/AF-{uniprot_id}-F1-model_v3.pdb"
                            alphafold_response_v3 = requests.get(alphafold_url_v3, timeout=30)
                            if alphafold_response_v3.status_code == 200 and alphafold_response_v3.text.strip():
                                self._current_pdb_text = alphafold_response_v3.text
                                self.statusBar().showMessage(f"Fetched AlphaFold structure (v3) for {uniprot_id}")
                                self.render_current_pdb()
                                return
            
            # Step 3: If no match found, provide helpful information
            self.statusBar().showMessage("No structure found in databases.")
            
            msg = f"Structure Search Results\n\n"
            msg += f"Sequence length: {len(protein_seq)} amino acids\n\n"
            msg += "No matching structure found in:\n"
            msg += "- RCSB PDB database\n"
            msg += "- AlphaFold DB (via UniProt)\n\n"
            msg += "Options:\n"
            msg += "1. Enter a PDB ID manually if you know a similar structure\n"
            msg += "2. Use external AlphaFold2 prediction tools for custom sequences\n"
            msg += "3. Check if the sequence corresponds to a known protein in UniProt\n\n"
            msg += "Note: AlphaFold DB contains predictions for proteins in UniProt.\n"
            msg += "Custom sequences may require external prediction tools."
            
            QMessageBox.information(self, "Structure Search", msg)
            
        except requests.exceptions.RequestException as e:
            QMessageBox.warning(self, "Network Error", 
                              f"Could not search databases. Error: {str(e)}\n\n"
                              "Please check your internet connection or try entering a PDB ID manually.")
        except Exception as e:
            QMessageBox.critical(self, "Error", f"Failed to search for structure: {str(e)}")

    def build_3dmol_html(self, pdb_text):
        # Use base64 encoding to safely embed PDB data in HTML
        import base64
        pdb_bytes = pdb_text.encode('utf-8')
        pdb_base64 = base64.b64encode(pdb_bytes).decode('utf-8')
        
        html = f"""
<!DOCTYPE html>
<html>
<head>
    <meta charset="utf-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <style>
        body {{ 
            margin: 0; 
            padding: 0; 
            overflow: hidden; 
            font-family: Arial, sans-serif;
        }}
        #viewer {{ 
            width: 100%; 
            height: 100vh; 
        }}
        .error-message {{
            padding: 20px;
            color: red;
            text-align: center;
        }}
        .loading {{
            padding: 20px;
            text-align: center;
            color: #666;
        }}
    </style>
</head>
<body>
    <div id="viewer">
        <div class="loading">Loading 3D viewer...</div>
    </div>
    <script src="https://cdnjs.cloudflare.com/ajax/libs/3Dmol/2.1.0/3Dmol-min.js" 
            onerror="handleScriptError()"></script>
    <script>
        function handleScriptError() {{
            document.getElementById("viewer").innerHTML = 
                '<div class="error-message">Failed to load 3Dmol.js library. Please check your internet connection.</div>';
        }}
        
        function initViewer() {{
            try {{
                // Check if 3Dmol is loaded
                if (typeof $3Dmol === 'undefined') {{
                    setTimeout(initViewer, 100);
                    return;
                }}
                
                // Decode base64 PDB data
                const pdbBase64 = '{pdb_base64}';
                const pdbData = atob(pdbBase64);
                
                // Create the 3D viewer
                let viewer = $3Dmol.createViewer("viewer", {{
                    backgroundColor: "white"
                }});
                
                // Add the PDB model
                viewer.addModel(pdbData, "pdb");
                
                // Set visualization style (cartoon with color spectrum)
                viewer.setStyle({{
                    "cartoon": {{
                        "color": "spectrum"
                    }}
                }});
                
                // Center and zoom to fit the molecule
                viewer.zoomTo();
                viewer.render();
                
                // Add mouse controls for rotation
                viewer.setBackgroundColor(0xffffff);
                
            }} catch (error) {{
                console.error("Error loading 3D molecule:", error);
                document.getElementById("viewer").innerHTML = 
                    '<div class="error-message">Error loading molecule: ' + error.message + '</div>';
            }}
        }}
        
        // Wait for the script to load, then initialize
        if (document.readyState === 'loading') {{
            document.addEventListener('DOMContentLoaded', initViewer);
        }} else {{
            // DOM is already loaded
            setTimeout(initViewer, 100);
        }}
    </script>
</body>
</html>
        """
        return html
    
    def load_fasta_file(self, target_widget=None):
        """Load a FASTA file and display its content in the target widget"""
        file_name, _ = QFileDialog.getOpenFileName(
            self, "Open FASTA File", "", "FASTA Files (*.fasta *.fa *.fna *.ffn *.faa *.frn)")
        
        if file_name:
            try:
                with open(file_name, 'r') as file:
                    content = file.read()
                    if target_widget:
                        target_widget.setText(content)
                    else:
                        self.sequence_input.setText(content)
                self.statusBar().showMessage(f"Loaded {file_name}")
            except Exception as e:
                QMessageBox.critical(self, "Error", f"Failed to load file: {str(e)}")
    
    def analyze_sequence(self):
        """Analyze the input DNA sequence"""
        sequence_text = self.sequence_input.toPlainText().strip()
        
        if not sequence_text:
            QMessageBox.warning(self, "Warning", "Please enter a DNA sequence first.")
            return
        
        try:
            # Parse FASTA format if it's in that format
            if sequence_text.startswith('>'):
                fasta = StringIO(sequence_text)
                record = next(SeqIO.parse(fasta, 'fasta'))
                sequence = str(record.seq).upper()
            else:
                # Treat as raw sequence
                sequence = ''.join(sequence_text.split()).upper()
            
            # Validate sequence
            if not self.validate_dna_sequence(sequence):
                QMessageBox.warning(self, "Invalid Sequence", 
                                  "Sequence contains invalid characters. Only A, T, C, G are allowed.")
                return
            
            # Calculate basic statistics
            self.show_basic_stats(sequence)

            # Reverse complement
            self.show_reverse_complement(sequence)

            # Codon analysis
            self.show_codon_analysis(sequence)
            
            # Find ORFs and translate
            self.analyze_orfs(sequence)
            
            # Translate to protein
            self.translate_sequence(sequence)
            
            # Store sequence for 3D visualization
            self._current_analyzed_sequence = sequence
            
        except Exception as e:
            QMessageBox.critical(self, "Error", f"Failed to analyze sequence: {str(e)}")
    
    def validate_dna_sequence(self, sequence):
        """Check if the sequence contains only valid DNA characters"""
        return all(base in 'ATCG' for base in sequence)
    
    def show_basic_stats(self, sequence):
        """Calculate and display basic sequence statistics with HTML formatting"""
        length = len(sequence)
        a_count = sequence.count('A')
        t_count = sequence.count('T')
        c_count = sequence.count('C')
        g_count = sequence.count('G')
        gc_content = gc_fraction(sequence) * 100
        at_content = (a_count + t_count) / length * 100
        
        # Check for start/stop codons
        start_codons = [m.start() for m in re.finditer('ATG', sequence)]
        stop_codons = [m.start() for m in re.finditer('(TAA|TAG|TGA)', sequence)]
        
        html = f"""
        <html>
        <head>
            <style>
                body {{ font-family: 'Segoe UI', Arial, sans-serif; padding: 15px; background-color: #f8f9fa; }}
                .stat-box {{ background-color: #ffffff; border-left: 4px solid #4a90e2; padding: 12px; margin: 10px 0; border-radius: 4px; }}
                .stat-label {{ color: #2c3e50; font-weight: 600; font-size: 11pt; }}
                .stat-value {{ color: #1a5490; font-weight: 700; font-size: 13pt; }}
                .nucleotide {{ display: inline-block; padding: 5px 12px; margin: 3px; border-radius: 4px; font-weight: 600; }}
                .nuc-a {{ background-color: #e8f5e9; color: #2e7d32; }}
                .nuc-t {{ background-color: #fff3e0; color: #e65100; }}
                .nuc-c {{ background-color: #e3f2fd; color: #1565c0; }}
                .nuc-g {{ background-color: #f3e5f5; color: #6a1b9a; }}
                .codon-info {{ background-color: #fff9c4; padding: 8px; border-radius: 4px; margin: 5px 0; }}
                h2 {{ color: #1a5490; margin-top: 20px; margin-bottom: 10px; }}
            </style>
        </head>
        <body>
            <div class="stat-box">
                <div class="stat-label">Sequence Length</div>
                <div class="stat-value">{length:,} bp</div>
            </div>
            
            <h2>Nucleotide Composition</h2>
            <div class="stat-box">
                <span class="nucleotide nuc-a">A: {a_count:,} ({a_count/length*100:.2f}%)</span>
                <span class="nucleotide nuc-t">T: {t_count:,} ({t_count/length*100:.2f}%)</span>
                <span class="nucleotide nuc-c">C: {c_count:,} ({c_count/length*100:.2f}%)</span>
                <span class="nucleotide nuc-g">G: {g_count:,} ({g_count/length*100:.2f}%)</span>
            </div>
            
            <div class="stat-box">
                <div class="stat-label">GC Content</div>
                <div class="stat-value">{gc_content:.2f}%</div>
            </div>
            
            <div class="stat-box">
                <div class="stat-label">AT Content</div>
                <div class="stat-value">{at_content:.2f}%</div>
            </div>
            
            <h2>Codon Information</h2>
            <div class="codon-info">
                <strong>Start Codons (ATG):</strong> {len(start_codons)}<br>
                <strong>Stop Codons (TAA, TAG, TGA):</strong> {len(stop_codons)}
            </div>
        </body>
        </html>
        """
        
        self.stats_text.setHtml(html)

    def show_reverse_complement(self, sequence):
        revcomp = str(Seq(sequence).reverse_complement())
        
        # Color code nucleotides
        def color_nucleotide(nuc):
            colors = {
                'A': '#2e7d32',  # Green
                'T': '#e65100',  # Orange
                'C': '#1565c0',  # Blue
                'G': '#6a1b9a'   # Purple
            }
            return colors.get(nuc, '#000000')
        
        html = """
        <html>
        <head>
            <style>
                body { font-family: 'Consolas', 'Monaco', monospace; font-size: 11pt; background-color: #f8f9fa; padding: 15px; }
                .header { color: #1a5490; font-weight: 700; font-size: 14pt; margin-bottom: 15px; }
                .sequence-line { margin: 5px 0; padding: 8px; background-color: #ffffff; border-radius: 4px; }
                .nuc-a { color: #2e7d32; font-weight: 600; }
                .nuc-t { color: #e65100; font-weight: 600; }
                .nuc-c { color: #1565c0; font-weight: 600; }
                .nuc-g { color: #6a1b9a; font-weight: 600; }
            </style>
        </head>
        <body>
            <div class="header">🔄 Reverse Complement Sequence</div>
        """
        
        for i in range(0, len(revcomp), 60):
            chunk = revcomp[i:i+60]
            colored_chunk = ""
            for nuc in chunk:
                if nuc == 'A':
                    colored_chunk += f'<span class="nuc-a">{nuc}</span>'
                elif nuc == 'T':
                    colored_chunk += f'<span class="nuc-t">{nuc}</span>'
                elif nuc == 'C':
                    colored_chunk += f'<span class="nuc-c">{nuc}</span>'
                elif nuc == 'G':
                    colored_chunk += f'<span class="nuc-g">{nuc}</span>'
                else:
                    colored_chunk += nuc
            html += f'<div class="sequence-line">{colored_chunk}</div>'
        
        html += '</body></html>'
        self.revcomp_text.setHtml(html)

    def show_codon_analysis(self, sequence):
        frames = []
        start_codons = {"ATG"}
        stop_codons = {"TAA", "TAG", "TGA"}

        for frame in range(3):
            codons = [sequence[i:i+3] for i in range(frame, len(sequence) - 2, 3)]
            starts = sum(1 for c in codons if c in start_codons)
            stops = sum(1 for c in codons if c in stop_codons)
            frames.append((frame + 1, len(codons), starts, stops, codons))

        text = "Codon Analysis (Forward Strand):\n\n"
        for frame_no, codon_count, starts, stops, codons in frames:
            text += f"Frame {frame_no}: {codon_count} codons\n"
            text += f"  Start (ATG): {starts}\n"
            text += f"  Stop (TAA/TAG/TGA): {stops}\n"
            preview = codons[:20]
            if preview:
                text += "  First codons (pos:codon):\n"
                for idx, codon in enumerate(preview):
                    pos = (frame_no - 1) + idx * 3 + 1
                    mark = ""
                    if codon == "ATG":
                        mark = " [START]"
                    elif codon in stop_codons:
                        mark = " [STOP]"
                    text += f"    {pos}:{codon}{mark}\n"
            text += "\n"

        self.codon_text.setText(text)
    
    def analyze_orfs(self, sequence):
        """Find and analyze open reading frames"""
        orfs = self.find_orfs_all_frames(sequence, include_reverse=True)
        orf_text = "Open Reading Frames (ORFs):\n\n"

        if not orfs:
            orf_text += "No complete ORFs found (start codon followed by in-frame stop codon).\n"
            self.orf_text.setText(orf_text)
            return

        orf_text += f"Total ORFs found: {len(orfs)}\n\n"
        for idx, orf in enumerate(orfs[:25], start=1):
            protein_preview = orf["protein"]
            if len(protein_preview) > 120:
                protein_preview = protein_preview[:120] + "..."

            orf_text += f"ORF {idx}:\n"
            orf_text += f"  Strand: {orf['strand']}\n"
            orf_text += f"  Frame: {orf['frame']}\n"
            orf_text += f"  Start: {orf['start']}  Stop: {orf['stop']}\n"
            orf_text += f"  Length: {orf['length_bp']} bp, {orf['length_aa']} aa\n"
            orf_text += f"  Protein: {protein_preview}\n\n"

        if len(orfs) > 25:
            orf_text += f"(Showing first 25 ORFs out of {len(orfs)})\n"

        self.orf_text.setText(orf_text)

    def find_orfs_in_frame(self, sequence, frame, strand_label, min_orf_bp=0):
        stop_codons = {"TAA", "TAG", "TGA"}
        orfs = []
        i = frame
        in_orf = False
        orf_start = None

        while i <= len(sequence) - 3:
            codon = sequence[i:i+3]
            if not in_orf:
                if codon == "ATG":
                    in_orf = True
                    orf_start = i
            else:
                if codon in stop_codons:
                    orf_end = i + 2
                    orf_seq = sequence[orf_start:orf_end+1]
                    if len(orf_seq) >= min_orf_bp:
                        protein = str(Seq(orf_seq).translate(to_stop=True))
                        orfs.append({
                            "strand": strand_label,
                            "frame": frame + 1,
                            "start": orf_start + 1,
                            "stop": orf_end + 1,
                            "length_bp": len(orf_seq),
                            "length_aa": len(protein),
                            "protein": protein,
                            "dna": orf_seq,
                        })
                    in_orf = False
                    orf_start = None
            i += 3

        return orfs

    def find_orfs_all_frames(self, sequence, include_reverse=True, min_orf_bp=0):
        all_orfs = []
        for frame in range(3):
            all_orfs.extend(self.find_orfs_in_frame(sequence, frame, "+", min_orf_bp=min_orf_bp))

        if include_reverse:
            revcomp = str(Seq(sequence).reverse_complement())
            for frame in range(3):
                all_orfs.extend(self.find_orfs_in_frame(revcomp, frame, "-", min_orf_bp=min_orf_bp))

        all_orfs.sort(key=lambda x: (x["length_bp"], x["length_aa"]), reverse=True)
        return all_orfs
    
    def translate_sequence(self, sequence):
        """Translate DNA sequence to protein"""
        protein = str(Seq(sequence).translate())
        
        # Format the protein sequence for better readability
        formatted_protein = ""
        for i in range(0, len(protein), 60):
            chunk = protein[i:i+60]
            formatted_protein += chunk + "\n"
        
        protein_text = "Protein Translation:\n\n"
        protein_text += f"Amino Acid Sequence ({len(protein)} residues):\n{formatted_protein}"
        
        self.protein_text.setText(protein_text)
    
    def compare_sequences(self):
        """Compare two DNA sequences for mutations"""
        seq1_text = self.seq1_input.toPlainText().strip()
        seq2_text = self.seq2_input.toPlainText().strip()
        
        if not seq1_text or not seq2_text:
            QMessageBox.warning(self, "Warning", "Please enter both sequences for comparison.")
            return
        
        try:
            # Parse sequences
            seq1 = self.parse_sequence(seq1_text)
            seq2 = self.parse_sequence(seq2_text)
            
            if not seq1 or not seq2:
                QMessageBox.warning(self, "Invalid Sequence", 
                                  "One or both sequences contain invalid characters. Only A, T, C, G are allowed.")
                return
            
            # Compare sequences
            self.perform_sequence_comparison(seq1, seq2)
            
        except Exception as e:
            QMessageBox.critical(self, "Error", f"Failed to compare sequences: {str(e)}")
    
    def parse_sequence(self, sequence_text):
        """Parse sequence from text, handling FASTA format if present"""
        if sequence_text.startswith('>'):
            fasta = StringIO(sequence_text)
            record = next(SeqIO.parse(fasta, 'fasta'))
            sequence = str(record.seq).upper()
        else:
            sequence = ''.join(sequence_text.split()).upper()
        
        if not self.validate_dna_sequence(sequence):
            return None
        
        return sequence
    
    def perform_sequence_comparison(self, seq1, seq2):
        """Compare two sequences and identify mutations"""
        len1, len2 = len(seq1), len(seq2)

        max_cells = 2_500_000
        if len1 * len2 > max_cells:
            QMessageBox.warning(
                self,
                "Sequences Too Large",
                "Sequences are too long for full global alignment in this MVP. Please use shorter sequences or implement banded alignment.",
            )
            return

        aln1, aln2 = self.needleman_wunsch_align(seq1, seq2)
        mutations = self.extract_mutations_from_alignment(aln1, aln2)

        rate_ref = mutations["total_changed_bases"] / len1 if len1 else 0.0
        rate_aln = mutations["total_changed_bases"] / len(aln1) if len(aln1) else 0.0
        
        # Create HTML report
        html_report = f"""
        <html>
        <head>
            <style>
                body {{ font-family: 'Segoe UI', Arial, sans-serif; padding: 15px; background-color: #f8f9fa; }}
                .header {{ color: #1a5490; font-size: 16pt; font-weight: 700; margin-bottom: 20px; }}
                .section {{ background-color: #ffffff; border-left: 4px solid #4a90e2; padding: 12px; margin: 15px 0; border-radius: 4px; }}
                .section-title {{ color: #2c3e50; font-weight: 600; font-size: 12pt; margin-bottom: 10px; }}
                .stat-box {{ display: inline-block; background-color: #e8f0f5; padding: 8px 15px; margin: 5px; border-radius: 4px; }}
                .stat-label {{ color: #495057; font-size: 9pt; }}
                .stat-value {{ color: #1a5490; font-weight: 700; font-size: 14pt; }}
                .mutation-item {{ padding: 5px; margin: 3px 0; background-color: #fff4e6; border-radius: 3px; font-family: 'Consolas', monospace; }}
                .substitution {{ border-left: 3px solid #e74c3c; }}
                .insertion {{ border-left: 3px solid #f39c12; }}
                .deletion {{ border-left: 3px solid #9b59b6; }}
                .transition {{ color: #27ae60; }}
                .transversion {{ color: #e74c3c; }}
            </style>
        </head>
        <body>
            <div class="header">🔬 Sequence Comparison Results</div>
            
            <div class="section">
                <div class="section-title">Sequence Information</div>
                <div class="stat-box">
                    <div class="stat-label">Reference Length</div>
                    <div class="stat-value">{len1:,} bp</div>
                </div>
                <div class="stat-box">
                    <div class="stat-label">Query Length</div>
                    <div class="stat-value">{len2:,} bp</div>
                </div>
                <div class="stat-box">
                    <div class="stat-label">Aligned Length</div>
                    <div class="stat-value">{len(aln1):,} columns</div>
                </div>
            </div>
            
            <div class="section">
                <div class="section-title">Mutations Detected</div>
                <div class="stat-box">
                    <div class="stat-label">Substitutions</div>
                    <div class="stat-value">{mutations['substitution_count']}</div>
                </div>
                <div class="stat-box">
                    <div class="stat-label">Insertions</div>
                    <div class="stat-value">{mutations['inserted_bases']} bases ({mutations['insertion_events']} events)</div>
                </div>
                <div class="stat-box">
                    <div class="stat-label">Deletions</div>
                    <div class="stat-value">{mutations['deleted_bases']} bases ({mutations['deletion_events']} events)</div>
                </div>
                <div class="stat-box">
                    <div class="stat-label">Transitions</div>
                    <div class="stat-value" style="color: #27ae60;">{mutations['transitions']}</div>
                </div>
                <div class="stat-box">
                    <div class="stat-label">Transversions</div>
                    <div class="stat-value" style="color: #e74c3c;">{mutations['transversions']}</div>
                </div>
            </div>
            
            <div class="section">
                <div class="section-title">Mutation Rates</div>
                <div class="stat-box">
                    <div class="stat-label">Per Reference Base</div>
                    <div class="stat-value">{rate_ref:.4f}</div>
                </div>
                <div class="stat-box">
                    <div class="stat-label">Per Alignment Column</div>
                    <div class="stat-value">{rate_aln:.4f}</div>
                </div>
            </div>
        """
        
        if mutations["substitutions"]:
            html_report += '<div class="section"><div class="section-title">Substitutions (first 15)</div>'
            for sub in mutations["substitutions"][:15]:
                cls_color = "transition" if sub['class'] == "transition" else "transversion"
                html_report += f'<div class="mutation-item substitution"><strong>Position {sub["position_ref"]}:</strong> <span style="color: #1a5490;">{sub["ref"]}</span> → <span style="color: #e74c3c;">{sub["alt"]}</span> <span class="{cls_color}">({sub["class"]})</span></div>'
            if len(mutations["substitutions"]) > 15:
                html_report += f'<div style="padding: 10px; color: #7f8c8d;">... and {len(mutations["substitutions"]) - 15} more substitutions</div>'
            html_report += '</div>'

        if mutations["insertions"]:
            html_report += '<div class="section"><div class="section-title">Insertions (first 10 events)</div>'
            for ins in mutations["insertions"][:10]:
                html_report += f'<div class="mutation-item insertion"><strong>After position {ins["position_ref"]}:</strong> +<span style="color: #f39c12;">{ins["sequence"]}</span></div>'
            if len(mutations["insertions"]) > 10:
                html_report += f'<div style="padding: 10px; color: #7f8c8d;">... and {len(mutations["insertions"]) - 10} more insertions</div>'
            html_report += '</div>'

        if mutations["deletions"]:
            html_report += '<div class="section"><div class="section-title">Deletions (first 10 events)</div>'
            for de in mutations["deletions"][:10]:
                html_report += f'<div class="mutation-item deletion"><strong>At position {de["position_ref"]}:</strong> -<span style="color: #9b59b6;">{de["sequence"]}</span></div>'
            if len(mutations["deletions"]) > 10:
                html_report += f'<div style="padding: 10px; color: #7f8c8d;">... and {len(mutations["deletions"]) - 10} more deletions</div>'
            html_report += '</div>'
        
        protein_report, protein_alignment_view = self.compare_proteins_mvp(seq1, seq2)
        html_report += f'<div class="section"><div class="section-title">Protein Impact Analysis</div><pre style="font-family: Consolas; background-color: #f8f9fa; padding: 10px; border-radius: 4px;">{protein_report}</pre></div>'
        
        html_report += '</body></html>'

        dna_alignment_view = self.format_alignment_view(aln1, aln2, chunk_size=80)
        self.dna_alignment_text.setHtml(dna_alignment_view)

        # Format protein alignment - use the HTML directly from compare_proteins_mvp
        self.protein_alignment_text.setHtml(protein_alignment_view)

        self.comparison_results.setHtml(html_report)

    def needleman_wunsch_align(self, seq1, seq2, match_score=1, mismatch_score=-1, gap_score=-1):
        n = len(seq1)
        m = len(seq2)

        score = np.zeros((n + 1, m + 1), dtype=np.int32)
        tb = np.zeros((n + 1, m + 1), dtype=np.uint8)

        for i in range(1, n + 1):
            score[i, 0] = score[i - 1, 0] + gap_score
            tb[i, 0] = 1
        for j in range(1, m + 1):
            score[0, j] = score[0, j - 1] + gap_score
            tb[0, j] = 2

        for i in range(1, n + 1):
            a = seq1[i - 1]
            for j in range(1, m + 1):
                b = seq2[j - 1]
                diag = score[i - 1, j - 1] + (match_score if a == b else mismatch_score)
                up = score[i - 1, j] + gap_score
                left = score[i, j - 1] + gap_score
                best = diag
                move = 0
                if up > best:
                    best = up
                    move = 1
                if left > best:
                    best = left
                    move = 2
                score[i, j] = best
                tb[i, j] = move

        aln1 = []
        aln2 = []
        i, j = n, m
        while i > 0 or j > 0:
            move = tb[i, j] if i >= 0 and j >= 0 else 0
            if i > 0 and j > 0 and move == 0:
                aln1.append(seq1[i - 1])
                aln2.append(seq2[j - 1])
                i -= 1
                j -= 1
            elif i > 0 and (j == 0 or move == 1):
                aln1.append(seq1[i - 1])
                aln2.append("-")
                i -= 1
            else:
                aln1.append("-")
                aln2.append(seq2[j - 1])
                j -= 1

        aln1.reverse()
        aln2.reverse()
        return "".join(aln1), "".join(aln2)

    def extract_mutations_from_alignment(self, aln_ref, aln_query):
        transitions_set = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}

        substitutions = []
        insertions = []
        deletions = []

        ref_pos = 0
        query_pos = 0
        i = 0
        while i < len(aln_ref):
            r = aln_ref[i]
            q = aln_query[i]

            if r != "-":
                ref_pos += 1
            if q != "-":
                query_pos += 1

            if r != "-" and q != "-" and r != q:
                cls = "transition" if (r, q) in transitions_set else "transversion"
                substitutions.append({
                    "position_ref": ref_pos,
                    "position_query": query_pos,
                    "ref": r,
                    "alt": q,
                    "class": cls,
                })
                i += 1
                continue

            if r == "-" and q != "-":
                start_ref_pos = ref_pos
                seq = [q]
                i += 1
                while i < len(aln_ref) and aln_ref[i] == "-" and aln_query[i] != "-":
                    seq.append(aln_query[i])
                    query_pos += 1
                    i += 1
                insertions.append({"position_ref": start_ref_pos, "sequence": "".join(seq)})
                continue

            if r != "-" and q == "-":
                start_ref_pos = ref_pos
                seq = [r]
                i += 1
                while i < len(aln_ref) and aln_ref[i] != "-" and aln_query[i] == "-":
                    ref_pos += 1
                    seq.append(aln_ref[i])
                    i += 1
                deletions.append({"position_ref": start_ref_pos, "sequence": "".join(seq)})
                continue

            i += 1

        transitions = sum(1 for s in substitutions if s["class"] == "transition")
        transversions = sum(1 for s in substitutions if s["class"] == "transversion")

        inserted_bases = sum(len(x["sequence"]) for x in insertions)
        deleted_bases = sum(len(x["sequence"]) for x in deletions)

        return {
            "substitutions": substitutions,
            "insertions": insertions,
            "deletions": deletions,
            "substitution_count": len(substitutions),
            "insertion_events": len(insertions),
            "deletion_events": len(deletions),
            "inserted_bases": inserted_bases,
            "deleted_bases": deleted_bases,
            "transitions": transitions,
            "transversions": transversions,
            "total_changed_bases": len(substitutions) + inserted_bases + deleted_bases,
        }

    def format_alignment_view(self, aln_ref, aln_query, chunk_size=80):
        """Format alignment with HTML coloring"""
        html_lines = ["""
        <html>
        <head>
            <style>
                body { font-family: 'Consolas', 'Monaco', monospace; font-size: 10pt; background-color: #f8f9fa; padding: 10px; }
                .match { color: #27ae60; font-weight: bold; }
                .mismatch { color: #e74c3c; font-weight: bold; }
                .gap { color: #95a5a6; }
                .symbol-match { color: #27ae60; }
                .symbol-mismatch { color: #e74c3c; }
                .line { margin: 2px 0; padding: 2px; }
                .ref-line { background-color: #e8f4f8; }
                .query-line { background-color: #fff4e6; }
                .info { color: #2c3e50; font-weight: 600; margin-bottom: 10px; }
            </style>
        </head>
        <body>
            <div class="info">Alignment: <span style="color: #27ae60;">|</span> = match, <span style="color: #e74c3c;">*</span> = mutation/gap</div>
        """]
        
        symbols = []
        for r, q in zip(aln_ref, aln_query):
            if r == q and r != "-":
                symbols.append(('<span class="symbol-match">|</span>', True))
            else:
                symbols.append(('<span class="symbol-mismatch">*</span>', False))
        
        def color_sequence(seq, is_match_line=False):
            colored = []
            for char in seq:
                if char == '-':
                    colored.append(f'<span class="gap">{char}</span>')
                elif is_match_line:
                    colored.append(f'<span class="match">{char}</span>')
                else:
                    colored.append(f'<span class="mismatch">{char}</span>')
            return ''.join(colored)
        
        for i in range(0, len(aln_ref), chunk_size):
            r_chunk = aln_ref[i:i+chunk_size]
            q_chunk = aln_query[i:i+chunk_size]
            s_chunk = symbols[i:i+chunk_size]
            
            # Check if this chunk is mostly matches
            matches = sum(1 for _, is_match in s_chunk if is_match)
            is_match_chunk = matches > len(s_chunk) * 0.7
            
            symbol_line = ''.join(s for s, _ in s_chunk)
            
            html_lines.append(f'<div class="line ref-line">{color_sequence(r_chunk, is_match_chunk)}</div>')
            html_lines.append(f'<div class="line">{symbol_line}</div>')
            html_lines.append(f'<div class="line query-line">{color_sequence(q_chunk, is_match_chunk)}</div>')
            html_lines.append('<br>')
        
        html_lines.append('</body></html>')
        return ''.join(html_lines)

    def get_longest_orf_protein(self, sequence):
        orfs = self.find_orfs_all_frames(sequence, include_reverse=False)
        if not orfs:
            return ""
        
        # Pour la comparaison, on veut l'ORF le plus long et le plus significatif
        # Mais on va aussi vérifier s'il y a des ORFs plus intéressants
        return orfs[0]["protein"]
    
    def get_best_protein_for_comparison(self, sequence):
        """Trouve la meilleure protéine pour la comparaison (traduction complète + ORFs)"""
        # D'abord, essayer la traduction complète
        full_protein = str(Seq(sequence).translate())
        
        # Ensuite, trouver les ORFs
        orfs = self.find_orfs_all_frames(sequence, include_reverse=False)
        
        if not orfs:
            return full_protein
        
        # Combiner la traduction complète avec les ORFs significatifs
        proteins = [full_protein]  # Commencer avec la traduction complète
        
        for orf in orfs[:2]:  # Ajouter les 2 premiers ORFs les plus longs
            if orf["length_aa"] >= 3:  # Au moins 3 acides aminés
                proteins.append(orf["protein"])
        
        # Retourner la combinaison qui capture le mieux les différences
        return "".join(proteins)

    def compare_proteins_mvp(self, seq1, seq2):
        # Utiliser la nouvelle fonction pour une meilleure comparaison
        prot1 = self.get_best_protein_for_comparison(seq1)
        prot2 = self.get_best_protein_for_comparison(seq2)

        report = "Protein impact (MVP heuristic):\n"
        if not prot1 or not prot2:
            report += "Unable to extract comparable proteins from ORFs in one or both sequences.\n"
            return report + "\n", "No protein ORF could be extracted for comparison.\n"

        aln1, aln2 = self.needleman_wunsch_align(prot1, prot2, match_score=2, mismatch_score=-1, gap_score=-2)
        aa_changes = sum(1 for a, b in zip(aln1, aln2) if a != b and a != "-" and b != "-")
        gaps = sum(1 for a, b in zip(aln1, aln2) if a == "-" or b == "-")

        if prot1 == prot2:
            impact = "silent (no amino-acid change detected in extracted ORF)"
        else:
            stop1 = prot1.find("*")
            stop2 = prot2.find("*")
            if (stop1 != -1 and (stop2 == -1 or stop1 < stop2)) or (stop2 != -1 and (stop1 == -1 or stop2 < stop1)):
                impact = "nonsense (premature stop suspected)"
            else:
                nt_diff = len(seq2) - len(seq1)
                if nt_diff % 3 != 0:
                    impact = "frameshift (length difference not multiple of 3)"
                else:
                    impact = "missense (amino-acid change detected)"

        report += f"Extracted ORF protein lengths: ref={len(prot1)} aa, query={len(prot2)} aa\n"
        report += f"Amino-acid differences (aligned): {aa_changes}\n"
        report += f"Gap columns (aligned): {gaps}\n"
        report += f"Impact classification: {impact}\n\n"

        view = self.format_alignment_view(aln1, aln2, chunk_size=80)
        return report, view

def main():
    app = QApplication(sys.argv)
    
    # Set application style
    app.setStyle('Fusion')
    
    # Create and show the main window
    window = DNAAnalyzer()
    window.show()
    
    sys.exit(app.exec())

if __name__ == "__main__":
    main()
