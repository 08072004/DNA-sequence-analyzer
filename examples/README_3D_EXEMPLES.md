# Exemples pour l'affichage 3D des protéines

## Méthode 1 : PDB ID (le plus simple, sans fichier)

1. Ouvre l’onglet **« Visualisation 3D »** dans l’app.
2. Dans **« PDB ID »**, entre un des identifiants ci-dessous.
3. Clique sur **« Fetch PDB »**.
4. Clique sur **« Render 3D »** puis **« Ouvrir dans le navigateur »** si besoin.

### PDB ID qui marchent (bibliothèque RCSB)

| PDB ID | Protéine |
|--------|----------|
| **4HHB** | Hémoglobine humaine (tétramère) |
| **1CRN** | Crambin (petite protéine) |
| **1HHO** | Hémoglobine (sous-unité) |
| **1LYZ** | Lysozyme (poulet) |
| **2LZM** | Lysozyme (autre forme) |
| **1INS** | Insuline |
| **2HHD** | Hémoglobine désoxy |
| **1UBQ** | Ubiquitine |
| **1GFL** | GFP (Green fluorescent protein) |
| **1CBN** | Barnase |

---

## Méthode 2 : Fetch AlphaFold avec une séquence protéique (fichiers FASTA)

Pour chaque fichier ci-dessous : ouvre le `.fasta`, **copie la ligne de séquence** (acides aminés, sans la ligne `>...`), colle dans **« Séquence protéique »** dans l’onglet **Visualisation 3D**, puis clique **« Fetch AlphaFold »**. Ensuite **« Render 3D »**.

### Fichiers d’exemple (séquences dans UniProt / AlphaFold DB)

| Fichier | Protéine | UniProt | Longueur |
|---------|----------|---------|----------|
| **example_3d_hemoglobin_alpha.fasta** | Sous-unité alpha de l’hémoglobine humaine | P69905 | 142 aa |
| **example_3d_hemoglobin_beta.fasta** | Sous-unité bêta de l’hémoglobine humaine | P68871 | 147 aa |
| **example_3d_lysozyme.fasta** | Lysozyme C (poulet) | P00698 | 129 aa |
| **example_3d_insulin.fasta** | Chaîne A de l’insuline humaine | P01308 | 21 aa |

**Remarque :** Pour l’insuline (chaîne courte), si Fetch AlphaFold ne trouve rien, utilise le PDB ID **1INS** avec **Fetch PDB**.

---

## Résumé

- **Sans fichier :** PDB ID **4HHB** ou **1CRN** → Fetch PDB → Render 3D.
- **Avec séquence :** un des `example_3d_*.fasta` → copier la séquence → Séquence protéique → Fetch AlphaFold → Render 3D.
