# Résolution BLAST sur Maestro -- 28 avril 2026

Ce mémo récapitule ce qu'on a découvert et ce qu'on a changé pour faire
fonctionner l'étape 05 (BLAST) sur Pasteur Maestro, sans télécharger
INPHARED. À garder pour référence quand le pipeline sera déployé sur un
autre cluster, ou quand quelqu'un d'autre reprendra le projet.

## Le problème

Le run du 2026-04-28 sur OM147 a produit un `blast_report.html` du type
"BLAST not run -- no INPHARED database found". Pourtant le module `blast`
est dispo sur Maestro et le cluster héberge des bases prêtes à l'emploi.

## Diagnostic

Trois faits, trouvés en interrogeant le cluster (`module avail`,
`echo $BLASTDB`, `ls /local/databases/index/blast2/`) :

1. **Maestro a un dossier de bases pré-installées** à
   `/local/databases/index/blast2/`, exposé via `$BLASTDB` dès qu'un
   module BLAST est chargé.
2. **Pas d'INPHARED** dans cette liste. Mais il y a `refseqn.*`
   (NCBI RefSeq nucléotide, multi-volume), `bacteria.*`, `embl_release_*`,
   `imgtrefseq.*`. RefSeq nucléotide contient les phages caractérisés
   publiés, c'est suffisant pour LF73_P4 / LI10_P4.
3. **Deux familles de modules BLAST coexistent** :
   - `blast/2.2.26` -- le vieux "blastall" de 2011. `module load blast`
     (sans plus) charge celui-ci par défaut. Pas de `blastdbcmd`, formats
     de sortie limités. **Pas ce qu'on veut.**
   - `blast+/X.Y.Z` -- BLAST+ moderne. `module load blast+` charge
     `blast+/2.17.0` (default à fin avril 2026). C'est cette version qui
     fournit `blastn`, `makeblastdb` et `blastdbcmd`.

L'installer `setup_inphared_db.sh` plantait par ailleurs sur une URL
"latest" inventée (`millardlab.org/phage_genomes/latest_*` -- 404).
INPHARED ne publie que des releases datées sur S3 :
`https://millardlab-inphared.s3.climb.ac.uk/<DATE>_genomes_excluding_refseq.fa.gz`.

## Changements appliqués

| Fichier | Changement |
|---|---|
| `config.sh::load_modules_blast` | Charge `blast+/2.17.0` (avec fallback `blast+`, puis `blast+/2.16.0`) au lieu du legacy `blast`. |
| `config.sh` (nouveau) | Variable `BLAST_SYSTEM_DB_PREFIX` qui pointe par défaut sur `/local/databases/index/blast2/refseqn`. Override via env / config si tu changes de cluster. |
| `common.sh::is_blast_index_prefix` | Nouveau helper -- détecte si un chemin pointe sur un index BLAST déjà construit (`.nhr`, `.nin`, `.nal`, ou `.00.nhr` pour multi-volume). |
| `common.sh::resolve_blast_db` | Réécrit pour accepter aussi bien un fasta qu'un *prefix* d'index pré-construit, avec ordre de résolution : CLI > config > système Maestro > install INPHARED user. |
| `steps/05_blast.sh` | Détecte si la DB résolue est déjà un index ; si oui, skip `makeblastdb`. Met à jour le HTML "BLAST skipped" avec les nouveaux chemins. |
| `TROUBLESHOOTING.md` | Deux nouvelles entrées : `[ENV] Maestro BLAST setup` et `[INPUT] setup_inphared_db.sh: latest URL is fictional`. |

## Comment relancer le step 5 sur OM147

Une fois ces fichiers copiés sur le cluster (ton workflow habituel) :

```bash
# Nettoie le rapport "BLAST skipped" produit la dernière fois
rm -f /pasteur/helix/projects/Phage3C/_projects/OMM12_shotgun/Camille/Claude/results_run1/OM147/05_blast/blast_report.html

# Relance uniquement l'étape 5
bash submit.sh \
    --samples OM147 \
    --reads-dir /pasteur/helix/projects/Phage3C/_projects/OMM12_shotgun/Camille/Claude/reads/ \
    --ref       /pasteur/helix/projects/Phage3C/_projects/OMM12_shotgun/Camille/Claude/multifasta.fasta \
    --out-dir   /pasteur/helix/projects/Phage3C/_projects/OMM12_shotgun/Camille/Claude/results_run1 \
    --phage-names OM147:LI10_P4 \
    --mode        denovo-with-breseq-single \
    --breseq-ref  /pasteur/helix/projects/Phage3C/_projects/OMM12_shotgun/Camille/Claude/LI10-P4.fasta \
    --breseq-gbk  /pasteur/helix/projects/Phage3C/_projects/OMM12_shotgun/Camille/Claude/LI10_P4.genbank \
    --partition common --threads 12 --memory-gb 60 \
    --steps 5 --resume
```

Dans `step05.log` tu dois voir :
```
BLAST DB resolved: /local/databases/index/blast2/refseqn
Using prebuilt BLAST DB: /local/databases/index/blast2/refseqn (no makeblastdb needed)
Running blastn (evalue=1e-5, max_targets=25)...
```

## Si tu veux INPHARED plus tard

RefSeq couvre les phages connus. Pour des phages divergents/nouveaux,
INPHARED reste utile. Pour l'installer :

```bash
# 1) Trouve la dernière release sur https://github.com/RyanCook94/inphared
#    (en avril 2026 c'est 14Apr2025).
# 2) Lance l'installer en lui passant l'URL datée :
INPHARED_URL=https://millardlab-inphared.s3.climb.ac.uk/14Apr2025_genomes_excluding_refseq.fa.gz \
    bash scripts/setup_inphared_db.sh
```

Une fois installé, `resolve_blast_db()` le préfèrera au système (ordre :
CLI > config > système > INPHARED user) **uniquement si** tu as supprimé
`BLAST_SYSTEM_DB_PREFIX` du config (sinon le système gagne). En pratique,
si tu veux INPHARED, passe-le explicitement avec
`--blast-db ~/databases/inphared/inphared.fa`.

## Si tu changes de cluster

Trois variables à inspecter dans `config.sh` :

- `BLAST_SYSTEM_DB_PREFIX` -- mettre à `""` ou pointer vers le `$BLASTDB`
  du nouveau cluster.
- `load_modules_blast()` -- adapter si la nomenclature des modules diffère
  (`module avail blast`).
- `INPHARED_DEFAULT_DIR` -- si tu installes INPHARED ailleurs que `~/databases/inphared`.
