# pipeline_phage_withAI -- Phase 1 (testing)

Cette phase couvre **les étapes 0, 1 et 2** : construction de l'index bactérien,
démixing + QC fastp, et assemblage SPAdes avec extraction du "best contig".
C'est le coeur du pipeline. Les étapes 3 (flags contamination), 4 (dnaapler +
pharokka), 5 (BLAST), 6 (breseq) et 7 (comparaison multi-clone) arriveront en
phase 2 une fois cette phase validée.

## Fichiers créés en phase 1

    pipeline_phage_withAI/
    ├── config.sh                          paths, module load par etape, parametres
    ├── common.sh                          helpers (log, find_sample_reads, ...)
    ├── run.sh                             runner principal (local)
    ├── steps/
    │   ├── 00_build_index.sh
    │   ├── 01_demix_and_qc.sh
    │   └── 02_assemble.sh
    └── scripts/
        └── select_best_contig.py          "largest with cov >= 20x"

## Comment tester sur tes samples existants (OM144, OM147)

Les reads et le multifasta sont deja dans `arboresence_generale/`.
**A lancer via `sbatch`** (pas directement `bash`, qui tournerait sur le login node).

```bash
cd /chemin/vers/projet_pipeline

# --- ATTENTION: remplace les chemins par tes vrais chemins cluster. ---

sbatch -c 12 --mem=60G --time=12:00:00 \
       --mail-user=csivelle --mail-type=begin,end,fail \
       --job-name=phage_test_p1 \
       --output=phage_test_p1_%j.out \
       --wrap="bash pipeline_phage_withAI/run.sh \
                    --samples OM144,OM147 \
                    --reads-dir /chemin/vers/reads \
                    --ref /chemin/vers/multifasta.fasta \
                    --out-dir \$PWD/results_test \
                    --phage-names OM144:LF73_P4,OM147:LI10_P4 \
                    --threads 12 --memory-gb 60 \
                    --steps 0,1,2"
```

Le flag `--steps 0,1,2` limite le run a la phase 1 (les steps 3-7 ne seront
pas appeles). Tu peux aussi juste faire `--steps 0` ou `--steps 1` pour
tester une etape isolee, une fois que la precedente a deja tourne.

### bash vs sbatch vs submit.sh

- **`bash run.sh ...`** : execute tout dans le shell courant. A n'utiliser
  QU'en session interactive (`salloc` / `srun --pty bash`), jamais sur
  le login node. Pratique pour debugger en voyant la sortie en live.
- **`sbatch --wrap="bash run.sh ..."`** (recommande ici) : SLURM gere les
  ressources, ton terminal est libre. Tous les samples tournent
  sequentiellement dans la meme allocation. C'est le mode choisi pour
  la phase 1 de validation.
- **`bash submit.sh ...`** (viendra en phase 2) : soumet plusieurs jobs
  SLURM independants avec job arrays et dependances. Chaque sample
  s'assemble en parallele sur un noeud different. Mode "production".

### Ou regarder la sortie

Deux fichiers recoivent la meme chose :

- `phage_test_p1_<jobid>.out` (dans le dossier d'ou tu as lance `sbatch`)
- `results_test/pipeline.log` (dans le `--out-dir`)

Pendant que le job tourne, tu peux suivre :

```bash
tail -f results_test/pipeline.log
# ou
squeue -u $USER
```

## Ce que le pipeline fait et ou il met les resultats

    results_test/
    ├── pipeline.log                       log global horodate
    ├── samples.tsv                        map sample -> R1,R2,phage_name
    ├── 00_index/
    │   ├── multifasta.{1..4}.bt2 + rev.{1,2}.bt2   index bowtie2
    │   └── bowtie2-build.log
    ├── OM144/
    │   ├── 01_demix/
    │   │   ├── phage_R1.fastq.gz   phage_R2.fastq.gz
    │   │   ├── fastp.html  fastp.json     rapport QC
    │   │   ├── bowtie2.log fastp.log step01.log
    │   │   └── read_counts.tsv            audit (input / post_demix / post_fastp)
    │   └── 02_assemble/
    │       ├── spades/                    sortie brute SPAdes (gardee pour audit)
    │       ├── best_contig.fasta          le contig selectionne
    │       ├── best_contig.fasta.selection.tsv  tous les candidats + flag chosen
    │       ├── selection_summary.tsv      1 ligne: sample length cov header
    │       └── step02.log
    └── OM147/
        └── ... (meme structure)

## A verifier apres un run reussi

Le pipeline fait deja les sanity checks R1=R2 en interne et meurt avec un
message clair si ca coince. Les verifications ci-dessous sont juste si tu
veux re-valider a la main.

**Integrite des paires** (au cas ou) :

```bash
# doit retourner 0 partout
for s in OM144 OM147; do
    n1=$(zcat results_test/$s/01_demix/phage_R1.fastq.gz | awk 'NR%4==1' | wc -l)
    n2=$(zcat results_test/$s/01_demix/phage_R2.fastq.gz | awk 'NR%4==1' | wc -l)
    echo "$s  R1=$n1  R2=$n2  diff=$((n1-n2))"
done
```

**Qualite de l'assemblage** : ouvrir le `fastp.html` et le `selection_summary.tsv`.
Le contig selectionne doit avoir `length` dans l'ordre de la taille attendue du
phage (typiquement 40-200 kb) et `cov` typiquement dans la fourchette 50-100x
que tu vises.

**Tous les candidats** (`best_contig.fasta.selection.tsv`) te montre ce que
SPAdes a produit et pourquoi un autre contig n'a pas ete choisi (length ou cov
trop faible). Pratique si la phase 1 est OK mais que la phase 3 (flags) signale
de la contamination.

## Rejouer une etape

- `--resume` : saute les etapes dont les outputs finaux existent deja.
- `--force` (PAS ENCORE ACTIF en phase 1) : rerun total.
- Suppression manuelle ciblee :
  - forcer un rebuild d'index : `rm -rf results_test/00_index`
  - forcer un redemix pour OM144 : `rm results_test/OM144/01_demix/phage_R[12].fastq.gz`
  - forcer un re-assemblage complet : `rm -rf results_test/OM144/02_assemble`
  - forcer juste la re-selection de contig (sans re-faire SPAdes) :
    `rm results_test/OM144/02_assemble/best_contig.fasta`

## Ce qui peut te surprendre par rapport a l'existant

- **Pas de `--length_required 50` pour fastp**. On est passe a 30 pour ne pas
  tout jeter avec des reads de 50 bp ; les autres options (`Q20`, detection
  adapter PE, `--correction`) sont conservees et alignees sur la version de
  ta collegue.
- **Selection du contig par "le plus grand avec cov >= 20x"**, pas "le plus
  couvert avec len >= 10 kb". C'est ce que tu avais demande (cas general 95%).
  Si un jour tu veux changer l'heuristique, le fichier a editer est
  `scripts/select_best_contig.py` (argument `--min-cov`) ou `COV_TARGET_MIN`
  dans `config.sh`.
- **Pas d'activation conda**, on utilise `module load` par etape. Chaque step
  fait `module purge` + load cible. Si tu as un profile qui auto-load des
  modules, ils seront vires ; ajoute-les dans `load_modules_clean()` si besoin.

## Retour attendu

Apres ton test, dis-moi :
1. L'index et le demix tournent bien ? Les paires R1/R2 sont equilibrees ?
2. SPAdes finit sans erreur et `best_contig.fasta` est coherent (taille +
   couverture attendues) ?
3. Est-ce qu'un des deux samples (OM144 ou OM147) declenche une erreur
   explicite "no contig passes filter" ? Dans quel cas c'est utile pour
   ajuster `MIN_CONTIG_SIZE` ou `COV_TARGET_MIN`.
4. Quelque chose d'etrange que je n'aurais pas prevu ?

Si tout va bien je lance la phase 2 : etapes 3 a 7, SLURM, README complet,
scripts de contamination / flags / k-mers.
