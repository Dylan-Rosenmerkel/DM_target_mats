/* Elements and compounds by their names in words, for the search */

/* 'gold Au tin Sn' becomes { gold: ['Au'], tin: ['Sn'] } */
const wordPairs = text => {
  const L = text.split(' ');
  return Object.fromEntries(L.flatMap((w, i) => (i % 2 ? [] : [[w, L[i + 1].split(',')]])));
};
const ELEMENT_NAME = wordPairs(
  'hydrogen H helium He lithium Li beryllium Be boron B carbon C nitrogen N oxygen O fluorine F neon Ne ' +
    'sodium Na magnesium Mg aluminium Al silicon Si phosphorus P sulfur S chlorine Cl argon Ar potassium K ' +
    'calcium Ca scandium Sc titanium Ti vanadium V chromium Cr manganese Mn iron Fe cobalt Co nickel Ni ' +
    'copper Cu zinc Zn gallium Ga germanium Ge arsenic As selenium Se bromine Br krypton Kr rubidium Rb ' +
    'strontium Sr yttrium Y zirconium Zr niobium Nb molybdenum Mo technetium Tc ruthenium Ru rhodium Rh ' +
    'palladium Pd silver Ag cadmium Cd indium In tin Sn antimony Sb tellurium Te iodine I xenon Xe caesium Cs ' +
    'barium Ba lanthanum La cerium Ce praseodymium Pr neodymium Nd promethium Pm samarium Sm europium Eu ' +
    'gadolinium Gd terbium Tb dysprosium Dy holmium Ho erbium Er thulium Tm ytterbium Yb lutetium Lu hafnium ' +
    'Hf tantalum Ta tungsten W rhenium Re osmium Os iridium Ir platinum Pt gold Au mercury Hg thallium Tl ' +
    'lead Pb bismuth Bi polonium Po astatine At radon Rn francium Fr radium Ra actinium Ac thorium Th ' +
    'protactinium Pa uranium U neptunium Np plutonium Pu americium Am curium Cm aluminum Al sulphur S cesium ' +
    'Cs',
);
/* the last word of the name of a compound */
const ANION_NAME = wordPairs(
  'hydride H boride B carbide C nitride N oxide O fluoride F silicide Si phosphide P sulfide S sulphide S ' +
    'chloride Cl germanide Ge arsenide As selenide Se bromide Br stannide Sn antimonide Sb telluride Te ' +
    'iodide I bismuthide Bi titanate Ti,O zirconate Zr,O stannate Sn,O niobate Nb,O tantalate Ta,O tungstate ' +
    'W,O aluminate Al,O silicate Si,O carbonate C,O phosphate P,O',
);
export const COMMON_NAME = {
  diamond: 'C',
  quartz: 'SiO2',
  silica: 'SiO2',
  alumina: 'Al2O3',
  sapphire: 'Al2O3',
  corundum: 'Al2O3',
  magnesia: 'MgO',
  titania: 'TiO2',
  zirconia: 'ZrO2',
  ceria: 'CeO2',
  galena: 'PbS',
  water: 'H2O',
  ammonia: 'NH3',
  methane: 'CH4',
  salt: 'NaCl',
  'table salt': 'NaCl',
};
const HOW_MANY = /^(mono|di|tri|tetra|penta|hexa|sesqui)(?=[a-z]{4})/;

/* 'silicon', 'gallium arsenide', 'molybdenum disulfide': the elements they name, or null. The last word may still be unfinished */
export function elementsNamed(text) {
  const L = text
    .toLowerCase()
    .split(/[\s()-]+/)
    .filter(Boolean);
  const read = (w, i) => {
    const x = ELEMENT_NAME[w] || ANION_NAME[w] || ANION_NAME[w.replace(HOW_MANY, '')];
    if (x || i < L.length - 1 || w.length < 3) return x;
    const near = Object.keys(ELEMENT_NAME).filter(n => n.startsWith(w));
    return new Set(near.map(n => ELEMENT_NAME[n][0])).size === 1 ? ELEMENT_NAME[near[0]] : null;
  };
  const found = L.map(read);
  return L.length && found.every(Boolean) ? [...new Set(found.flat())] : null;
}
