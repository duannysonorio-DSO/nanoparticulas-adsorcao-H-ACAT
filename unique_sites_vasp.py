#!/usr/bin/env python3
import argparse
import os
import numpy as np
from collections import Counter
from ase import Atom
from ase.io import read, write
from ase.data import covalent_radii, atomic_numbers
from acat.adsorption_sites import ClusterAdsorptionSites

# distancias H-metal (literatura + 0.2 A)
H_METAL_BOND = {
    'Fe': {'top': 1.85, 'bridge': 2.00, 'hollow': 2.10},
    'Co': {'top': 1.80, 'bridge': 1.95, 'hollow': 2.05},
    'Ni': {'top': 1.75, 'bridge': 1.90, 'hollow': 2.00},
    'Cu': {'top': 1.75, 'bridge': 1.90, 'hollow': 2.00},
    'Ru': {'top': 1.90, 'bridge': 2.05, 'hollow': 2.15},
    'Rh': {'top': 1.85, 'bridge': 2.00, 'hollow': 2.10},
    'Pd': {'top': 1.85, 'bridge': 2.00, 'hollow': 2.10},
    'Ag': {'top': 1.90, 'bridge': 2.05, 'hollow': 2.15},
    'Ir': {'top': 1.85, 'bridge': 2.00, 'hollow': 2.10},
    'Pt': {'top': 1.70, 'bridge': 1.90, 'hollow': 2.05},
    'Au': {'top': 1.95, 'bridge': 2.10, 'hollow': 2.20}
}
DEFAULT_DIST = {'top': 1.85, 'bridge': 2.00, 'hollow': 2.10}

# nomes de sitio do acat
SITE_DISTANCE_MAP = {
    'ontop': 'top',
    'bridge': 'bridge',
    'shortbridge': 'bridge',
    'longbridge': 'bridge',
    'fcc': 'hollow',
    'hcp': 'hollow',
    '4fold': 'hollow',
    '6fold': 'hollow'
}

PT_NN = 2.775  # distancia de vizinho do Pt (A)


def detect_shell_metal(atoms, shell_fraction=0.4):
    com = atoms.get_center_of_mass()
    distances = np.linalg.norm(atoms.positions - com, axis=1)
    n_shell = int(len(atoms) * shell_fraction)
    shell_indices = np.argsort(distances)[-n_shell:]
    shell_symbols = [atoms[i].symbol for i in shell_indices
                     if atoms[i].symbol not in ['H', 'C', 'O', 'N']]
    if not shell_symbols:
        return atoms[0].symbol
    return Counter(shell_symbols).most_common(1)[0][0]


def mean_nn_distance(atoms):
    d = atoms.get_all_distances()
    np.fill_diagonal(d, np.inf)
    return d.min(axis=1).mean()


def find_sites(atoms, tol):
    # o acat reconhece os sitios pela geometria do Pt, entao a NP e
    # reescalada pro tamanho do Pt e as posicoes voltam pra escala original
    com = atoms.get_center_of_mass()
    f = PT_NN / mean_nn_distance(atoms)
    scaled = atoms.copy()
    scaled.positions = com + (atoms.positions - com) * f
    for atom in scaled:
        atom.symbol = 'Pt'
    cas = ClusterAdsorptionSites(scaled, surrogate_metal='Pt', tol=tol)
    sites = cas.get_unique_sites()
    for s in sites:
        s['position'] = com + (s['position'] - com) / f
    return sites, f


def check_H_collisions(atoms, H_index, tolerance=0.15):
    H_pos = atoms[H_index].position
    H_radius = covalent_radii[atomic_numbers['H']]
    for i, atom in enumerate(atoms):
        if i == H_index:
            continue
        other_radius = covalent_radii[atomic_numbers[atom.symbol]]
        min_allowed = H_radius + other_radius - tolerance
        dist = np.linalg.norm(H_pos - atom.position)
        if dist < min_allowed:
            print(f"   colisao: H-{atom.symbol} = {dist:.2f} A (min {min_allowed:.2f} A)")
            return True
    return False


def reposition_H_radially(atoms, site, target_bond_dist):
    site_pos = site['position']
    com = atoms.get_center_of_mass()
    direction = site_pos - com
    direction /= np.linalg.norm(direction)

    all_distances = np.linalg.norm(atoms.positions - site_pos, axis=1)
    closest_idx = np.argmin(all_distances)
    metal_pos = atoms[closest_idx].position

    dist_vector = metal_pos - site_pos
    r_vector = dist_vector - np.dot(dist_vector, direction) * direction
    r = np.linalg.norm(r_vector)

    if target_bond_dist > r:
        height = np.sqrt(target_bond_dist**2 - r**2)
    else:
        height = 1.0

    for attempt in range(6):
        H_pos = site_pos + height * direction
        atoms.append(Atom('H', H_pos))
        H_index = len(atoms) - 1
        if not check_H_collisions(atoms, H_index):
            return height
        atoms.pop()
        height += 0.2
        print(f"   subindo o H para {height:.2f} A")

    atoms.append(Atom('H', site_pos + height * direction))
    print("   aceito mesmo assim (pode estar perto demais)")
    return height


p = argparse.ArgumentParser(description="Gera POSCAR com H em cada sitio unico da NP (ACAT)")
p.add_argument("poscar")
p.add_argument("--top", type=float, help="distancia H-metal no ontop (A)")
p.add_argument("--bridge", type=float, help="distancia H-metal no bridge (A)")
p.add_argument("--hollow", type=float, help="distancia H-metal nos hollow fcc/hcp/4fold (A)")
p.add_argument("--tol", type=float, default=0.1, help="tolerancia do acat (default 0.1)")
args = p.parse_args()

atoms = read(args.poscar, format='vasp')
atoms.pbc = False

shell_metal = detect_shell_metal(atoms)
dist = dict(H_METAL_BOND.get(shell_metal, DEFAULT_DIST))
for k in ('top', 'bridge', 'hollow'):
    if getattr(args, k) is not None:
        dist[k] = getattr(args, k)
print(f"Metal da casca: {shell_metal}  distancias: {dist}")

unique_sites, f = find_sites(atoms, args.tol)
print(f"Sitios unicos: {len(unique_sites)} (escala {f:.3f})")

log = open("sitios.csv", "w")
log.write("pasta,sitio,superficie,metais,dist_alvo_A,altura_A,dist_H_metal_min_A\n")

for sidx, site in enumerate(unique_sites, start=1):
    raw_site_type = site['site'].lower()
    mapped_type = SITE_DISTANCE_MAP.get(raw_site_type, 'top')
    target_dist = dist[mapped_type]

    folder_name = f"{sidx:03}_{raw_site_type}"
    os.makedirs(folder_name, exist_ok=True)

    atoms_ads = atoms.copy()
    print(f"Sitio {sidx}: {raw_site_type} -> dist {mapped_type} ({target_dist:.2f} A)")
    h = reposition_H_radially(atoms_ads, site, target_dist)
    dmin = atoms_ads.get_distances(len(atoms_ads) - 1, range(len(atoms))).min()

    write(os.path.join(folder_name, "POSCAR"), atoms_ads, format='vasp', vasp5=True, direct=True)
    metais = "-".join(atoms[i].symbol for i in site['indices'])
    log.write(f"{folder_name},{raw_site_type},{site['surface']},{metais},{target_dist:.2f},{h:.3f},{dmin:.3f}\n")

log.close()
print("pronto (resumo em sitios.csv)")
