# nanoparticulas-adsorcao-H-ACAT

Script para gerar os POSCAR com um H adsorvido em cada sitio unico de uma nanoparticula, usando o ACAT para achar os sitios. Usei nas nanoparticulas core-shell de 116 atomos do meu doutorado (FAPESP 2024/16774-0).

O script pega a nanoparticula relaxada, reescala ela pro tamanho do Pt (o ACAT reconhece os sitios pela geometria do Pt), acha os sitios unicos e coloca o H em cada um na direção radial (do centro da NP pro sitio), com a distancia H-metal da tabela `H_METAL_BOND` (depende do metal da casca). Se o H ficar muito perto de algum atomo ele sobe 0.2 A e tenta de novo. Cada sitio vira uma pasta (`001_ontop`, `002_bridge`, `003_fcc`...) com o POSCAR, e o resumo fica em `sitios.csv`.

## Instalação

Usei python 3.8, acat 1.7.1, ase 3.23.0 e numpy 1.24.4

```
pip install acat==1.7.1 ase==3.23.0 numpy==1.24.4
```

## Como usar

```
python unique_sites_vasp.py CONTCAR
```

Da pra trocar as distancias da tabela (em A) e a tolerancia do acat:

```
python unique_sites_vasp.py CONTCAR --top 1.70 --bridge 1.90 --hollow 1.80 --tol 0.1
```

Depois é so copiar INCAR, KPOINTS e POTCAR pra cada pasta (o H fica no final do POSCAR, entao o POTCAR tem que ter o H por ultimo).

O `sitios.csv` tem pra cada pasta o tipo de sitio, a superficie (vertex, edge, fcc111, fcc100), os metais do sitio, a distancia usada e a menor distancia H-metal que ficou.

## Obs

- ontop usa a distancia de top, bridge a de bridge e fcc, hcp e 4fold a de hollow.
- Nas NPs puras do trabalho eu usei: Ag 1.70/1.90/1.80, Au 1.60/1.80/2.00, Ir top 1.70, Rh top 1.65 e bridge 1.95 (top/bridge/hollow).
- Em algumas NPs o ACAT nao acha todos os sitios (na Au pura ele nao acha o hcp), pra essas usei outro codigo.
