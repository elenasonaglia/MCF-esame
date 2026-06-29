# =====================================================================
# COSTANTI FISICHE E TAVOLA PERIODICA COMPLETA
# =====================================================================

E_CHARGE = 1.602176634e-19  # Carica elementare (C)
EPS0 = 8.8541878128e-12     # Costante dielettrica del vuoto (F/m)
MEV_TO_J = 1.602176634e-13  # Conversione MeV -> Joule

# Tavola periodica: associa il Simbolo a (Nome, Numero Atomico Z, Raggio Atomico in pm)
#  'None' indica dati non disponibili.
PERIODIC_TABLE = {
    "H":  ("Idrogeno", 1, 37),       "He": ("Elio", 2, 32),          "Li": ("Litio", 3, 134),         "Be": ("Berillio", 4, 90),
    "B":  ("Boro", 5, 82),           "C":  ("Carbonio", 6, 77),      "N":  ("Azoto", 7, 75),          "O":  ("Ossigeno", 8, 73),
    "F":  ("Fluoro", 9, 71),         "Ne": ("Neon", 10, 69),         "Na": ("Sodio", 11, 154),        "Mg": ("Magnesio", 12, 130),
    "Al": ("Alluminio", 13, 118),    "Si": ("Silicio", 14, 111),     "P":  ("Fosforo", 15, 106),      "S":  ("Zolfo", 16, 102),
    "Cl": ("Cloro", 17, 99),         "Ar": ("Argon", 18, 97),         "K":  ("Potassio", 19, 196),     "Ca": ("Calcio", 20, 174),
    "Sc": ("Scandio", 21, 144),      "Ti": ("Titanio", 22, 132),     "V":  ("Vanadio", 23, 125),      "Cr": ("Cromo", 24, 128),
    "Mn": ("Manganese", 25, 127),    "Fe": ("Ferro", 26, 126),       "Co": ("Cobalto", 27, 125),      "Ni": ("Nichel", 28, 124),
    "Cu": ("Rame", 29, 128),         "Zn": ("Zinco", 30, 138),       "Ga": ("Gallio", 31, 126),       "Ge": ("Germanio", 32, 122),
    "As": ("Arsenico", 33, 119),     "Se": ("Selenio", 34, 116),     "Br": ("Bromo", 35, 114),        "Kr": ("Kripton", 36, 110),
    "Rb": ("Rubidio", 37, 211),      "Sr": ("Stronzio", 38, 192),     "Y":  ("Ittrio", 39, 162),       "Zr": ("Zirconio", 40, 148),
    "Nb": ("Niobio", 41, 137),       "Mo": ("Molibdeno", 42, 145),    "Tc": ("Tecnezio", 43, 156),     "Ru": ("Rutenio", 44, 126),
    "Rh": ("Rodio", 45, 135),        "Pd": ("Palladio", 46, 131),     "Ag": ("Argento", 47, 144),      "Cd": ("Cadmio", 48, 151),
    "In": ("Indio", 49, 167),        "Sn": ("Stagno", 50, 140),       "Sb": ("Antimonio", 51, 140),    "Te": ("Tellurio", 52, 142),
    "I":  ("Iodio", 53, 133),        "Xe": ("Xenon", 54, 130),        "Cs": ("Cesio", 55, 225),        "Ba": ("Bario", 56, 198),
    "La": ("Lantanio", 57, 169),     "Ce": ("Cerio", 58, 165),        "Pr": ("Praseodimio", 59, 165),  "Nd": ("Neodimio", 60, 164),
    "Pm": ("Promezio", 61, 163),     "Sm": ("Samario", 62, 162),      "Eu": ("Europio", 63, 185),      "Gd": ("Gadolinio", 64, 161),
    "Tb": ("Terbio", 65, 159),       "Dy": ("Disprosio", 66, 159),    "Ho": ("Olmio", 67, 158),        "Er": ("Erbio", 68, 157),
    "Tm": ("Tulio", 69, 156),        "Yb": ("Itterbio", 70, 174),     "Lu": ("Lutezio", 71, 156),      "Hf": ("Afnio", 72, 144),
    "Ta": ("Tantalio", 73, 134),     "W":  ("Tungsteno", 74, 130),    "Re": ("Renio", 75, 128),        "Os": ("Osmio", 76, 126),
    "Ir": ("Iridio", 77, 127),       "Pt": ("Platino", 78, 130),      "Au": ("Oro", 79, 134),          "Hg": ("Mercurio", 80, 149),
    "Tl": ("Tallio", 81, 148),       "Pb": ("Piombo", 82, 147),       "Bi": ("Bismuto", 83, 146),      "Po": ("Polonio", 84, 146),
    "At": ("Astato", 85, 145),       "Rn": ("Radon", 86, 145),        "Fr": ("Francio", 87, 242),      "Ra": ("Radio", 88, 223),
    "Ac": ("Attinio", 89, 188),      "Th": ("Torio", 90, 179),        "Pa": ("Protoattinio", 91, 161), "U":  ("Uranio", 92, 156),
    "Np": ("Nettunio", 93, 155),     "Pu": ("Plutonio", 94, 159),     "Am": ("Americio", 95, 173),     "Cm": ("Curio", 96, 174),
    "Bk": ("Berkelio", 97, 170),     "Cf": ("Californio", 98, 186),   "Es": ("Einsteinio", 99, 186),   "Fm": ("Fermio", 100,  None),
    "Md": ("Mendelevio", 101,  None), "No": ("Nobelio", 102,  None),    "Lr": ("Laurenzio", 103,  None),  "Rf": ("Rutherfordio", 104,  None),
    "Db": ("Dubnio", 105,  None),     "Sg": ("Seaborgio", 106,  None),  "Bh": ("Bohrio", 107,  None),    "Hs": ("Assio", 108,  None),
    "Mt": ("Meitnerio", 109,  None),  "Ds": ("Darmstadtio", 110,  None),"Rg": ("Roentgenio", 111,  None),"Cn": ("Copernicio", 112,  None),
    "Nh": ("Nihonio", 113,  None),    "Fl": ("Flerovio", 114,  None),   "Mc": ("Moscovio", 115,  None),  "Lv": ("Livermorio", 116,  None),
    "Ts": ("Tennessinio", 117,  None),"Og": ("Oganesson", 118,  None)
}