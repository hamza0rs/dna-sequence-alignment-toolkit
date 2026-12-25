# Publier le projet sur GitHub

## A. Créer le dépôt sur GitHub

1. Connectez-vous à GitHub avec le compte du groupe (ou le compte du responsable).
2. Cliquez sur **New repository**.
3. Choisissez le nom `dna-sequence-alignment-toolkit`.
4. Sélectionnez `Public` (la fiche du TP demande une publication GitHub).
5. Ne cochez pas l'option pour ajouter automatiquement un README, un `.gitignore` ou une licence : ces fichiers sont déjà dans le projet.
6. Cliquez sur **Create repository** et gardez l'adresse HTTPS affichée, par exemple `https://github.com/USERNAME/dna-sequence-alignment-toolkit.git`.

## B. Initialiser le dépôt local

Ouvrez PowerShell dans le dossier `DNA_Sequence_Alignment_Toolkit` :

```powershell
git init
git branch -M main
git add .
git status
git commit -m "Initial commit - DNA sequence analysis toolkit"
```

Avant `git commit`, vérifiez que le code, les fichiers FASTA de test, les tests, les résultats et le rapport sont bien présents.

## C. Connecter et pousser le dépôt

Remplacez l'URL d'exemple par l'URL réelle du dépôt GitHub créé à l'étape A :

```powershell
git remote add origin https://github.com/USERNAME/dna-sequence-alignment-toolkit.git
git remote -v
git push -u origin main
```

GitHub peut ouvrir une fenêtre de navigateur pour l'authentification. N'insérez jamais votre mot de passe ou un token dans un fichier du projet.

## D. Vérifier la publication

1. Rechargez la page du dépôt GitHub.
2. Vérifiez que `README.md`, `dna_toolkit/`, `data/`, `tests/`, `report/` et `results/` apparaissent.
3. Ouvrez `README.md` depuis GitHub et vérifiez les commandes d'installation et d'exécution.
4. Copiez l'URL du dépôt public dans `report/report.tex` et dans la section GitHub du présent README, puis recompilez le PDF.

## E. Envoyer des modifications ultérieures

```powershell
git status
git add .
git commit -m "Describe the changes"
git push
```

## F. Si Git indique que l'identité n'est pas configurée

Utilisez le nom de l'auteur tel qu'il doit apparaître dans l'historique Git et l'adresse e-mail associée au compte GitHub :

```powershell
git config --global user.name "HAMZA RASMI"
git config --global user.email "YOUR_GITHUB_EMAIL"
```

Le `user.name` Git est le nom d'auteur des commits ; il n'est pas nécessairement identique au pseudo GitHub. L'adresse e-mail doit être celle que vous souhaitez associer aux commits.
