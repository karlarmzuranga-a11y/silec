/*****************************************************************************
 * SITIOS POTENCIALES PARA ESTABLOS LECHEROS INTENSIVOS - MEXICO
 * Google Earth Engine (Code Editor, JavaScript)
 *
 * Uso: Estado -> Municipio -> Localidad (el modelo se calcula en un radio de RADIO_KM alrededor de ella).
 * Mapa en degradado: 0 % rojo - 25 % morado - 50 % amarillo - 75 % naranja - 100 % verde
 * Clic en cualquier punto -> % de potencial y por que.  Panel -> informe para el productor.
 *
 * Modelo:
 *   1) Exclusion: pendiente, urbano/agua, cercania a nucleos de poblacion, ANP, laderas
 *      (los derechos de agua del acuifero NO se modelan: el productor debe verificarlos)
 *   2) Indice de Idoneidad territorial  II = criterios cumplidos / criterios totales
 *   3) Ecuacion de acoplamiento fisico-biotico (condicion inicial S0 = II):
 *        dS/dt = k*nabla2S + beta*f(P_t-1, E_t) - gamma*C_L(t)
 *        nabla2S     : conectividad espacial (8 vecinos)                     [fisico]
 *        f(P,E)  : balance hidrico P(t-1) - ETreal(t)                     [fisico]
 *        C_L(t)  : carga calorica sobre la vaca (ITH con Tmax, may-sep)    [biotico]
 *      Diferencias finitas explicitas, pasos de 5 anos, Dt = 1/n.
 *   4) Rendimiento potencial (Sanchez-Cohen): Y = Ypot*(1 - IAF), IAF = 1 - S
 *
 * Autora: K. Q. Ramirez Uranga (URUZA-UACh) - Coautor: I. Sanchez-Cohen (INIFAP)
 *****************************************************************************/

// ============================================================================
// 0. CONFIGURACION
// ============================================================================
var CARPETA = 'projects/confident-slice-510323-t7/assets';
var BASE = CARPETA + '/';
var A = {
  estados:     BASE + 'ESTADOS',
  municipios:  BASE + 'mun23gw',
  localidades: BASE + 'LOCALIDADES',
  anpFed:      BASE + 'anp_federales',
  anpMun:      BASE + 'anp_municipales',
  edaf:        BASE + 'eda251mgw',
  // La degradacion de suelos no forma parte del II del articulo (4 criterios: arcilla, acceso, suelos salinos/sodicos, RTP)
  laderas:     BASE + 'rpotdladgw',
  rtp:         BASE + 'rtp1mgw',
  subcuencas:  BASE + 'subcu1mgw',
  clima:       BASE + 'clima_establos_mx_v2'   // se crea solo la primera vez (tarea en Tasks)
};
// Los shapes opcionales que no esten subidos se omiten solos (aviso en la Consola).

// --- Exclusion ---
var PEND_MAX = 5;          // % (K-State MF3392: 2-5 %; Univ. Kentucky ID-202: evitar > 6 %)
var URB_FRAC = 0.3;        // fraccion construida del pixel para considerarlo urbano
var AGUA_FRAC = 0.5;       // fraccion de agua del pixel
var DIST_POBLADO_M = 500;  // m desde nucleos de poblacion (separacion por olor en establos: 135-655 m, Wu et al., 2019;
                           // 171-205 m, Huang y Guo, 2019) -> 500 m como valor conservador
// Nucleo de poblacion = muchas CASAS juntas (Google Open Buildings v3: huellas de edificios en Mexico).
// Las casas son edificios chicos; las naves de un establo son grandes, asi que no cuentan como poblado.
var CASA_AREA_MAX = 400;   // m2 - edificio "tipo casa"
var OB_CONFIANZA = 0.70;   // confianza minima de la deteccion
var CASAS_MIN = 20;        // casas en un radio de ~250 m para considerarlo poblado
var RADIO_KM = 5;          // radio analizado alrededor de la localidad

// --- Criterios del II ---
var ARCILLA_MIN    = 250;  // g/kg = 25 % (K-State MF3392)
var ACCESO_MAX_MIN = 60;   // min a ciudad (acceso a mercado/acopio: Nong et al., 2024; Moisa et al., 2025)

// --- Ecuacion ---
var K = 0.4, BETA = 0.3, GAMMA = 0.3;   // pesos (suman 1)
var ITH_UMBRAL  = 72;                   // inicio de estres calorico (Armstrong, 1994)
var ITH_REF_MAX = 90;                   // estres severo -> C_L = 1
var D_MIN = -200, D_MAX = 200;          // mm/ano para normalizar P - ETr
var ANIO_INI = 1997, ANIO_FIN = 2024;
var PASO = 5;                           // anos por paso de tiempo
var HIST_INI = 2005, HIST_FIN = 2014;   // historico CMIP6 (metodo delta)
var FUT_INI  = 2026, FUT_FIN  = 2045;   // horizonte del escenario
var FUT_CLIM_INI = 2036;                // decada usada para el clima futuro (2036-2045)
var ESCENARIO = 'ssp245';
var MODELOS = ['MRI-ESM2-0'];           // para el paper: agregar mas modelos y exportar el clima

// --- Modo de uso ---
// true  = version para ti (investigacion): botones de validacion y CSV de todo el municipio.
// false = version para productores (la que publiques como App): solo mapa, informe y CSV de la localidad.
var MODO_INVESTIGADORA = false;

// --- Validacion ---
// Marca los establos existentes con la herramienta de puntos del mapa, en una capa llamada "establos".
var N_AZAR = 200;   // puntos al azar para comparar contra los establos (curva ROC/AUC)

// --- Produccion ---
var YPOT = 36;   // L/vaca/dia en termoneutralidad (ITH < 71), Rodriguez-Venegas et al. 2023

// --- Salida ---
var ESCALA = 100;                                        // m
var PROY = ee.Projection('EPSG:6372').atScale(ESCALA);
var PROY_CLIMA = ee.Projection('EPSG:6372').atScale(5000);
var OPACIDAD = 0.55;
var NIV = [
  {color: 'd73027', emoji: '\uD83D\uDD34', nombre: 'SIN POTENCIAL (0 %)'},
  {color: '7b3294', emoji: '\uD83D\uDFE3', nombre: 'POTENCIAL BAJO (25 %)'},
  {color: 'ffd700', emoji: '\uD83D\uDFE1', nombre: 'POTENCIAL MEDIO (50 %)'},
  {color: 'ff8c00', emoji: '\uD83D\uDFE0', nombre: 'BUEN POTENCIAL (75 %)'},
  {color: '1a9850', emoji: '\uD83D\uDFE2', nombre: 'ALTO POTENCIAL (100 %)'}
];
var PALETA = NIV.map(function (n) { return n.color; });

// ============================================================================
// 1. AUXILIARES
// ============================================================================
function aNumero(v) { return ee.Number.parse(ee.String(v)); }
function textoDe(f) {
  return ee.List(f.toDictionary().values())
    .map(function (v) { return ee.Algorithms.If(v, ee.String(v), ''); })
    .join(' ').toLowerCase();
}
function marcarSi(fc, palabras) {
  return fc.map(function (f) {
    var t = textoDe(f);
    var hits = ee.List(palabras).map(function (p) { return t.index(p).gte(0); });
    return f.set('marca', ee.Number(hits.reduce(ee.Reducer.max())));
  }).filter(ee.Filter.eq('marca', 1));
}
function aEscala(img) {
  return img.reduceResolution({reducer: ee.Reducer.mean(), maxPixels: 1024}).reproject(PROY);
}
function gruesa(img) { return img.reproject(PROY_CLIMA).resample('bilinear'); }  // clima: 5 km suavizado
function ith(T, HR) {   // NRC (1971); T en C, HR en %
  return T.expression('(1.8*t + 32) - (0.55 - 0.0055*hr) * (1.8*t - 26.8)', {t: T, hr: HR});
}
function buscarCampo(props, candidatos) {
  var up = props.map(function (p) { return p.toUpperCase(); });
  for (var i = 0; i < candidatos.length; i++) {
    var j = up.indexOf(candidatos[i]);
    if (j >= 0) return props[j];
  }
  return null;
}
function rb(i) { return i.resample('bilinear'); }

var EXISTE = {};
function hay(k) { return EXISTE[A[k]] === true; }
function fcOpt(k) { return hay(k) ? ee.FeatureCollection(A[k]) : ee.FeatureCollection([]); }

// ============================================================================
// 2. CAPAS NACIONALES
// ============================================================================
// Relieve: el DEM se lleva primero a 100 m y ahi se calcula la pendiente del sitio
// (evita que edificios, arboles y ruido del modelo de superficie inflen la pendiente)
var alos = ee.ImageCollection('JAXA/ALOS/AW3D30/V4_1');
var dem30 = alos.select('DSM').mosaic().setDefaultProjection(alos.first().select('DSM').projection());
var altitud = aEscala(dem30).rename('altitud');
var pendiente = ee.Terrain.slope(altitud).multiply(Math.PI / 180).tan().multiply(100).rename('pendiente');

var wc = ee.ImageCollection('ESA/WorldCover/v200').first().select('Map');
var fracUrb = aEscala(wc.eq(50));
var fracAgua = aEscala(wc.eq(80));
// Edificios detectados por satelite (Google Open Buildings v3): las casas definen los poblados
var edificios = ee.FeatureCollection('GOOGLE/Research/open-buildings/v3/polygons');

function distanciaPoblado(zona) {
  var casas = edificios.filterBounds(zona)
    .filter(ee.Filter.and(ee.Filter.gte('confidence', OB_CONFIANZA),
                          ee.Filter.lte('area_in_meters', CASA_AREA_MAX)))
    .map(function (f) { return ee.Feature(f.geometry().centroid(1), {uno: 1}); });
  var conteo = casas.reduceToImage(['uno'], ee.Reducer.sum()).unmask(0).reproject(PROY);
  var casasCerca = conteo.reduceNeighborhood({reducer: ee.Reducer.sum(),
    kernel: ee.Kernel.circle({radius: 2.5, units: 'pixels'})}).reproject(PROY);
  var nucleo = casasCerca.gte(CASAS_MIN);
  // Solo hace falta medir distancias cortas (hasta DIST_POBLADO_M): vecindario pequeno = calculo rapido
  var vecindario = Math.ceil(DIST_POBLADO_M / ESCALA) + 5;
  var dist = nucleo.fastDistanceTransform(vecindario).sqrt().multiply(ESCALA).unmask(1e9).reproject(PROY);
  return {nucleo: nucleo, dist: dist};
}

var arcilla = rb(ee.Image('projects/soilgrids-isric/clay_mean'))
  .select(['clay_0-5cm_mean', 'clay_5-15cm_mean', 'clay_15-30cm_mean']).reduce(ee.Reducer.mean());
var acceso = ee.Image('projects/malariaatlasproject/assets/accessibility/accessibility_to_cities/2015_v1_0')
  .select('accessibility');

// --- Clima (TerraClimate mensual, ~4.6 km) ---
var terra  = ee.ImageCollection('IDAHO_EPSCOR/TERRACLIMATE');
var chirps = ee.ImageCollection('UCSB-CHG/CHIRPS/PENTAD');
var BLOQUES = [];
for (var yb = ANIO_INI; yb <= ANIO_FIN; yb += PASO) BLOQUES.push(yb);
function finB(y) { return Math.min(y + PASO - 1, ANIO_FIN); }
var N_ANIOS = ANIO_FIN - ANIO_INI + 1;

// ITH con temperatura MAXIMA mensual (tmmx) y HR a esa temperatura (presion de vapor, vap)
function ithTerra(img) {
  var T = img.select('tmmx').multiply(0.1);
  var e = img.select('vap').multiply(0.001);                                   // kPa
  var es = T.expression('0.6108 * exp(17.27*t/(t+237.3))', {t: T});
  return ith(T, e.divide(es).multiply(100).min(100)).rename('ith');
}
function normC(x) { return x.subtract(ITH_UMBRAL).divide(ITH_REF_MAX - ITH_UMBRAL).clamp(0, 1); }
function fNorm(D) { return D.subtract(D_MIN).divide(D_MAX - D_MIN).multiply(2).subtract(1).clamp(-1, 1); }
function terraRango(y0, y1) { return terra.filter(ee.Filter.calendarRange(y0, y1, 'year')); }
function ithVerano(y0, y1) {
  return terraRango(y0, y1).filter(ee.Filter.calendarRange(5, 9, 'month')).map(ithTerra).mean();
}
// ITH con temperatura MEDIA diaria ((Tmax + Tmin)/2): base para estimar la perdida de leche
function ithTerraMedio(img) {
  var T = img.select('tmmx').add(img.select('tmmn')).multiply(0.05);
  var e = img.select('vap').multiply(0.001);
  var es = T.expression('0.6108 * exp(17.27*t/(t+237.3))', {t: T});
  return ith(T, e.divide(es).multiply(100).min(100)).rename('ith_medio');
}
function ithVeranoMedio(y0, y1) {
  return terraRango(y0, y1).filter(ee.Filter.calendarRange(5, 9, 'month')).map(ithTerraMedio).mean();
}
function lluvia(y0, y1) {
  return chirps.filter(ee.Filter.calendarRange(y0, y1, 'year')).select('precipitation').sum()
    .divide(y1 - y0 + 1).rename('lluvia');
}
function terraAnual(banda, y0, y1) {
  return terraRango(y0, y1).select(banda).sum().multiply(0.1).divide(y1 - y0 + 1);
}
function Dper(y0, y1) { return lluvia(y0 - 1, y1 - 1).subtract(terraAnual('aet', y0, y1)).rename('D'); }

var gddp = ee.ImageCollection('NASA/GDDP-CMIP6').filter(ee.Filter.inList('model', MODELOS))
  .filter(ee.Filter.calendarRange(5, 9, 'month'));
function ithGDDP(esc, y0, y1) {
  var m = gddp.filter(ee.Filter.eq('scenario', esc)).filter(ee.Filter.calendarRange(y0, y1, 'year'))
    .select(['tasmax', 'hurs']).mean();
  return ith(m.select('tasmax').subtract(273.15), m.select('hurs').min(100));
}

// Todas las variables climaticas en una sola imagen (bandas)
function calcularClima() {
  var bandas = [];
  BLOQUES.forEach(function (y) {
    bandas.push(normC(ithVerano(y, finB(y))).rename('C_' + y));
    bandas.push(Dper(y, finB(y)).rename('D_' + y));
  });
  var ithB = ithVerano(ANIO_INI, ANIO_FIN);
  var delta = ithGDDP(ESCENARIO, FUT_CLIM_INI, FUT_FIN).subtract(ithGDDP('historical', HIST_INI, HIST_FIN))
    .resample('bilinear');
  var ithF = ithB.add(delta);
  var ithMedB = ithVeranoMedio(ANIO_INI, ANIO_FIN);
  var ithMes = terraRango(ANIO_INI, ANIO_FIN).map(ithTerra);
  var meses = ithMes.map(function (i) { return i.gte(ITH_UMBRAL); }).sum().divide(N_ANIOS);
  var mesesF = ithMes.map(function (i) { return i.add(delta).gte(ITH_UMBRAL); }).sum().divide(N_ANIOS);
  var Dm = Dper(ANIO_INI, ANIO_FIN);
  var P = lluvia(ANIO_INI, ANIO_FIN);
  return ee.Image.cat(bandas.concat([
    ithB.rename('ith'), ithF.rename('ith_fut'), meses.rename('meses'), mesesF.rename('meses_fut'),
    ithMedB.rename('ith_medio'), ithMedB.add(delta).rename('ith_medio_fut'),
    Dm.rename('D'), P.rename('lluvia'), P.divide(terraAnual('pet', ANIO_INI, ANIO_FIN)).rename('aridez'),
    normC(ithF).rename('C_fut'), fNorm(Dm).rename('f_base')
  ])).toFloat();
}
var CLIMA = null;   // se asigna al iniciar (asset precalculado o calculo al vuelo)

function exportarClima() {
  Export.image.toAsset({
    image: calcularClima(), description: 'clima_establos_mx_v2', assetId: A.clima,
    region: ee.Geometry.Rectangle([-118.5, 14.3, -86.5, 32.8], null, false),
    crs: 'EPSG:6372', scale: 5000, maxPixels: 1e10
  });
}

var KERNEL8 = ee.Kernel.fixed(3, 3, [[1, 1, 1], [1, 0, 1], [1, 1, 1]], -1, -1, false);

// ============================================================================
// 3. MODELO PARA UN MUNICIPIO
// ============================================================================
function modelo(region) {
  var zona = region.buffer(2000);

  // 3.1 Exclusiones (1 = excluido por esa razon)
  var anp = fcOpt('anpFed').merge(fcOpt('anpMun')).filterBounds(zona);
  var laderasAltas = marcarSi(fcOpt('laderas').filterBounds(zona), ['alto', 'alta']);
  // Urbano = construccion densa DENTRO de un poblado (asi las naves de los establos no cuentan como zona urbana)
  var pob = distanciaPoblado(zona);
  var urbano = fracUrb.gte(URB_FRAC).and(pob.nucleo).or(fracAgua.gte(AGUA_FRAC));
  var excl = ee.Image.cat(
    pendiente.gt(PEND_MAX).rename('ex_pendiente'),
    urbano.rename('ex_urbano_agua'),
    pob.dist.lt(DIST_POBLADO_M).and(urbano.not()).rename('ex_poblado'),
    ee.Image(0).paint(anp, 1).rename('ex_anp'),
    ee.Image(0).paint(laderasAltas, 1).rename('ex_laderas')
  ).unmask(0).reproject(PROY);
  var mascara = excl.reduce(ee.Reducer.max()).eq(0).clip(zona);

  // 3.2 Criterios del II (1 = cumple). Solo entran los shapes que existen.
  var lista = [
    arcilla.gte(ARCILLA_MIN).rename('arcilla'),
    acceso.lte(ACCESO_MAX_MIN).rename('acceso')
  ];
  if (hay('degrad')) {
    lista.push(ee.Image(1).paint(marcarSi(fcOpt('degrad').filterBounds(zona), ['fuerte', 'extrem']), 0)
      .rename('degradacion'));
  }
  if (hay('rtp')) {
    lista.push(ee.Image(1).paint(fcOpt('rtp').filterBounds(zona), 0).rename('fuera_RTP'));
  }
  if (hay('edaf')) {
    lista.push(ee.Image(1).paint(marcarSi(fcOpt('edaf').filterBounds(zona),
      ['salin', 'sodic', 's\u00F3dic', 'solonch', 'solonetz']), 0).rename('edafologia'));
  }
  var criterios = ee.Image.cat(lista).unmask(0).reproject(PROY);
  var II = criterios.reduce(ee.Reducer.mean()).updateMask(mascara).rename('II');

  // 3.3 Ecuacion: un paso por bloque de PASO anos (Dt = 1/n)
  function paso(S, f, C, dt) {
    var vecinos = S.unmask(0).convolve(KERNEL8).divide(8);
    var dS = vecinos.subtract(S).multiply(K).add(f.multiply(BETA)).subtract(C.multiply(GAMMA));
    return S.add(dS.multiply(dt)).clamp(0, 1).updateMask(mascara).reproject(PROY).rename('S');
  }
  var S_act = II.reproject(PROY);
  BLOQUES.forEach(function (y) {
    S_act = paso(S_act, fNorm(CLIMA.select('D_' + y)), CLIMA.select('C_' + y), 1 / BLOQUES.length);
  });
  S_act = S_act.clip(region);
  var nFut = Math.ceil((FUT_FIN - FUT_INI + 1) / PASO);
  var S_fut = II.reproject(PROY);
  for (var j = 0; j < nFut; j++) {
    S_fut = paso(S_fut, CLIMA.select('f_base'), CLIMA.select('C_fut'), 1 / nFut);
  }
  S_fut = S_fut.clip(region);

  // 3.4 Niveles 0-4 (excluidos = 0) y superficie continua para el mapa
  function nivelDe(S) { return S.unmask(0).multiply(4).round().clip(region).reproject(PROY).rename('nivel'); }
  var nivel = nivelDe(S_act), nivelFut = nivelDe(S_fut);
  function suave(S) {
    return S.unmask(0).focalMean({radius: 1.5, kernelType: 'circle', units: 'pixels'})
      .reproject(PROY).clip(region);
  }
  var aprov = mascara.clip(region).unmask(0);

  // 3.5 Pila para estadisticas: los criterios se evaluan SOLO en terreno aprovechable
  var pila = ee.Image.cat(
    nivel.eq(0).rename('n0'), nivel.eq(1).rename('n1'), nivel.eq(2).rename('n2'),
    nivel.eq(3).rename('n3'), nivel.eq(4).rename('n4'),
    aprov.rename('aprovechable'),
    nivel.divide(4).rename('puntaje'),
    nivel.divide(4).updateMask(mascara).rename('puntaje_aprov'),
    nivelFut.divide(4).updateMask(mascara).rename('puntaje_fut_aprov'),
    nivelFut.gte(3).rename('buena_fut'),
    criterios.updateMask(mascara), excl,
    CLIMA.select(['ith', 'ith_fut', 'ith_medio', 'ith_medio_fut', 'meses', 'meses_fut', 'D', 'lluvia', 'aridez']),
    II, S_act.rename('S'), S_fut.rename('S_fut'), pendiente, altitud
  );
  return {nivel: nivel, nivelFut: nivelFut, II: II, pila: pila, continuo: suave(S_act), continuoFut: suave(S_fut)};
}

// ============================================================================
// 4. INFORME PARA EL PRODUCTOR
// ============================================================================
var CRIT = {
  arcilla: {
    si: 'El suelo tiene suficiente arcilla (\u2265 25 %). Se compacta bien en corrales y protege el subsuelo de los escurrimientos de esti\u00E9rcol y orina.',
    no: 'El suelo tiene poca arcilla (< 25 %). Los escurrimientos de esti\u00E9rcol y orina se infiltran m\u00E1s f\u00E1cil hacia el subsuelo.',
    rec: 'Compactar o recubrir el piso de corrales y lagunas de esti\u00E9rcol (arcilla compactada o geomembrana).'},
  edafologia: {
    si: 'El suelo no tiene problemas de sales ni sodio.',
    no: 'El suelo es salino o s\u00F3dico: se encharca, forma lodo y afecta los forrajes.',
    rec: 'Hacer un estudio de suelo antes de construir; piso de concreto en \u00E1reas de manejo.'},
  degradacion: {
    si: 'El suelo no presenta degradaci\u00F3n fuerte.',
    no: 'El suelo tiene degradaci\u00F3n fuerte o extrema (erosi\u00F3n, p\u00E9rdida de fertilidad).',
    rec: 'Planear drenajes, evitar desmontes y proteger los bordes con vegetaci\u00F3n.'},
  acceso: {
    si: 'Est\u00E1 a menos de ' + ACCESO_MAX_MIN + ' min de una ciudad: es m\u00E1s f\u00E1cil entregar la leche y conseguir insumos y servicio veterinario.',
    no: 'Est\u00E1 a m\u00E1s de ' + ACCESO_MAX_MIN + ' min de una ciudad: el transporte de leche e insumos cuesta m\u00E1s.',
    rec: 'Considerar tanque fr\u00EDo y acordar la ruta de recolecci\u00F3n con la planta o el centro de acopio.'},
  fuera_RTP: {
    si: 'No est\u00E1 en una regi\u00F3n prioritaria para la conservaci\u00F3n.',
    no: 'Est\u00E1 dentro de una Regi\u00F3n Terrestre Prioritaria para la conservaci\u00F3n (CONABIO).',
    rec: 'Puede haber m\u00E1s requisitos ambientales; consultar con SEMARNAT antes de construir.'}
};
var EXCL = {
  ex_pendiente:   'Terreno con m\u00E1s de ' + PEND_MAX + ' % de pendiente (cerros, lomer\u00EDos): los corrales se erosionan y los escurrimientos no se controlan.',
  ex_urbano_agua: 'Zona urbana o cuerpo de agua.',
  ex_poblado:     'A menos de ' + DIST_POBLADO_M + ' m de un poblado (zona con muchas casas): olores y moscas generan conflictos con los vecinos.',
  ex_anp:         '\u00C1rea Natural Protegida: no se permite este uso.',
  ex_laderas:     'Riesgo alto de deslizamiento de laderas.'
};
var CONCLUSION = [
  'NO es apto para un establo intensivo.',
  'Tiene varias limitantes importantes. No se recomienda, salvo que se resuelvan (suelo, acceso o calor).',
  'Tiene condiciones a medias: un establo es posible, pero las limitantes elevan costos o riesgos. Conviene compararlo con otros sitios cercanos.',
  'Es bueno para un establo; tiene alguna limitante que se puede manejar con inversi\u00F3n (ver recomendaciones).',
  'Re\u00FAne casi todas las condiciones para un establo intensivo. Es recomendable; aun as\u00ED, haga estudio de suelo y verifique sus derechos de agua antes de invertir.'
];

var AVISO_CALOR = '\u26A0 OJO: el terreno es bueno, pero el clima es caluroso (estr\u00E9s por calor moderado o mayor). ' +
  'Para producir bien se necesita infraestructura de enfriamiento: sombras, ventiladores y aspersores.';

function textoCalor(v, dias, vMedio) {
  if (v === null || v === undefined) return 'sin dato';
  var t = 'ITH m\u00E1ximo de verano = ' + v.toFixed(1) + ' \u2192 ';
  var cat;
  if (v < 68) cat = 'las vacas est\u00E1n c\u00F3modas en las horas de m\u00E1s calor.';
  else if (v < 72) cat = 'inicio de estr\u00E9s: las vacas de alta producci\u00F3n empiezan a resentir el calor (Zimbelman et al., 2009).';
  else if (v < 80) cat = 'estr\u00E9s por calor LEVE: comen menos y bajan algo de leche. Necesitan sombra y agua fresca.';
  else if (v < 90) cat = 'estr\u00E9s por calor MODERADO: baja la producci\u00F3n y la fertilidad. Se necesitan sombras, ventiladores y aspersores.';
  else cat = 'estr\u00E9s por calor SEVERO: hay riesgo para la salud. El enfriamiento intensivo es indispensable.';
  t += cat;
  if (dias !== null && dias !== undefined)
    t += '\n     Meses al a\u00F1o en que la hora m\u00E1s caliente supera ITH ' + ITH_UMBRAL + ': \u2248 ' + dias.toFixed(1) + '.';
  if (vMedio !== null && vMedio !== undefined) {
    t += '\n     ITH promedio del d\u00EDa en verano = ' + vMedio.toFixed(1) + '.';
    t += vMedio > 69 ? ' P\u00E9rdida estimada: \u2248 ' + (0.41 * (vMedio - 69)).toFixed(1) +
         ' kg de leche por vaca al d\u00EDa (Bouraoui et al., 2002).' : ' Sin p\u00E9rdida de leche esperada por calor.';
  }
  return t;
}
function textoAridez(a) {
  if (a === null || a === undefined) return 'sin dato';
  var c = a < 0.05 ? 'hiper\u00E1rido' : a < 0.2 ? '\u00E1rido' : a < 0.5 ? 'semi\u00E1rido' : a < 0.65 ? 'subh\u00FAmedo seco' : 'h\u00FAmedo';
  return '\u00CDndice de aridez (lluvia / evaporaci\u00F3n potencial) = ' + a.toFixed(2) + ' \u2192 clima ' + c.toUpperCase() + '.';
}

function informe(d, titulo, esPunto) {
  var pc = function (v) { return (v === null || v === undefined) ? 'n/d' : Math.round(v * 100) + ' %'; };
  var L = ['\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550', titulo, '\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550', ''];
  var ex = Object.keys(EXCL).filter(function (k) { return d[k] > (esPunto ? 0 : 0.005); });
  var niv, nivF;

  // --- Veredicto ---
  if (esPunto) {
    niv = Math.round((d.puntaje || 0) * 4);
    L.push(NIV[niv].emoji + ' ' + NIV[niv].nombre + '   (idoneidad S = ' +
           (d.S === null || d.S === undefined ? '0 %' : pc(d.S)) + ')');
    L.push(ex.length ? 'AQU\u00CD NO SE PUEDE CONSTRUIR.' : 'Este punto ' + CONCLUSION[niv].charAt(0).toLowerCase() + CONCLUSION[niv].slice(1));
    if (!ex.length && niv >= 2 && d.ith >= 80) L.push(AVISO_CALOR);
    L.push('');
  } else {
    var aprov = d.aprovechable || 0;
    niv = (aprov < 0.02 || d.puntaje_aprov === null) ? 0 : Math.round(d.puntaje_aprov * 4);
    L.push('TERRENO APROVECHABLE: ' + pc(aprov) + ' del \u00E1rea (el resto tiene restricciones).');
    L.push(NIV[niv].emoji + ' En ese terreno: ' + NIV[niv].nombre);
    L.push('El terreno aprovechable ' + CONCLUSION[niv].charAt(0).toLowerCase() + CONCLUSION[niv].slice(1));
    if (niv >= 2 && d.ith >= 80) L.push(AVISO_CALOR);
    L.push('');
    L.push('\u00BFC\u00D3MO EST\u00C1 REPARTIDO TODO EL TERRENO?');
    for (var i = 4; i >= 0; i--) L.push('  ' + NIV[i].emoji + ' ' + NIV[i].nombre + ': ' + pc(d['n' + i]));
    L.push('  (el rojo incluye las zonas donde no se puede construir)', '');
  }

  if (ex.length) {
    L.push(esPunto ? '\u26D4 POR QU\u00C9 NO SE PUEDE CONSTRUIR AQU\u00CD:' : '\u26D4 DONDE NO SE PUEDE CONSTRUIR (pueden sobreponerse):');
    ex.forEach(function (k) { L.push('  \u2022 ' + EXCL[k] + (esPunto ? '' : ' \u2014 ' + pc(d[k]) + ' del \u00E1rea')); });
    L.push('');
  }

  // --- Criterios (en terreno aprovechable) ---
  var ok = [], mal = [];
  Object.keys(CRIT).forEach(function (k) {
    if (d[k] === undefined || d[k] === null) return;
    if (d[k] >= 0.5) ok.push('  \u2714 ' + CRIT[k].si + (esPunto ? '' : ' (' + pc(d[k]) + ')'));
    else mal.push('  \u2718 ' + CRIT[k].no + (esPunto ? '' : ' (solo cumple ' + pc(d[k]) + ')') +
                  '\n     \u2192 Qu\u00E9 hacer: ' + CRIT[k].rec);
  });
  var sufijo = esPunto ? '' : ' (en el terreno aprovechable)';
  if (ok.length) { L.push('\u2705 LO QUE FAVORECE' + sufijo + ':'); L = L.concat(ok); L.push(''); }
  if (mal.length) { L.push('\u26A0 LO QUE LIMITA Y QU\u00C9 HACER' + sufijo + ':'); L = L.concat(mal); L.push(''); }

  // --- Clima y agua ---
  L.push('\uD83C\uDF21 EL CALOR Y LAS VACAS (mayo\u2013septiembre, hora de m\u00E1s calor):');
  L.push('  Hoy: ' + textoCalor(d.ith, d.meses, d.ith_medio));
  L.push('  En ' + FUT_FIN + ' (' + ESCENARIO + '): ' + textoCalor(d.ith_fut, d.meses_fut, d.ith_medio_fut), '');
  L.push('\uD83D\uDCA7 EL AGUA:');
  L.push('  Lluvia media: ' + (d.lluvia === null || d.lluvia === undefined ? 'n/d' : Math.round(d.lluvia) + ' mm/a\u00F1o') + '.');
  L.push('  ' + textoAridez(d.aridez));
  if (d.aridez !== null && d.aridez !== undefined && d.aridez < 0.5)
    L.push('  Casi toda la lluvia se evapora: el agua del establo y el forraje depender\u00E1n de pozos y riego.');
  L.push('  \u26A0 Este an\u00E1lisis NO eval\u00FAa los derechos de agua del acu\u00EDfero: verifique con CONAGUA que cuenta con concesi\u00F3n o derechos antes de invertir.');
  L.push('');

  // --- Produccion ---
  if (d.S !== null && d.S !== undefined) {
    L.push('\uD83E\uDD5B RENDIMIENTO POTENCIAL ESTIMADO' + sufijo + ':');
    L.push('  Hoy: \u2248 ' + (YPOT * d.S).toFixed(0) + ' L/vaca/d\u00EDa de ' + YPOT + ' posibles (afectaci\u00F3n ' + pc(1 - d.S) + ').');
    if (d.S_fut !== null && d.S_fut !== undefined)
      L.push('  En ' + FUT_FIN + ': \u2248 ' + (YPOT * d.S_fut).toFixed(0) + ' L/vaca/d\u00EDa (afectaci\u00F3n ' + pc(1 - d.S_fut) + ').');
    L.push('  Modelo de S\u00E1nchez-Cohen: Y = Ypot \u00D7 (1 \u2212 IAF), con IAF = 1 \u2212 S;');
    L.push('  S ya integra el terreno, la conectividad, el agua y el calor (ecuaci\u00F3n).', '');
  }

  // --- Futuro ---
  L.push('\uD83D\uDD2E A FUTURO (' + FUT_FIN + ', ' + ESCENARIO + '):');
  if (esPunto) {
    nivF = Math.round((d.S_fut || 0) * 4);
    L.push('  Este punto pasar\u00EDa a: ' + NIV[nivF].emoji + ' ' + NIV[nivF].nombre + '.');
  } else {
    nivF = (d.puntaje_fut_aprov === null || d.puntaje_fut_aprov === undefined) ? 0 : Math.round(d.puntaje_fut_aprov * 4);
    L.push('  El terreno aprovechable pasar\u00EDa a: ' + NIV[nivF].emoji + ' ' + NIV[nivF].nombre +
           (nivF < niv ? ' \u2014 empeora, sobre todo por m\u00E1s calor.' : nivF > niv ? ' \u2014 mejora.' : ' \u2014 se mantiene.'));
    L.push('  Terreno con buen o alto potencial en ' + FUT_FIN + ': ' + pc(d.buena_fut) + ' del \u00E1rea total.');
  }
  return L.join('\n');
}

// ============================================================================
// 4b. TABLAS CSV
// ============================================================================
function nombresCriterios() {
  var n = ['arcilla', 'acceso'];
  if (hay('degrad')) n.push('degradacion');
  if (hay('rtp')) n.push('fuera_RTP');
  if (hay('edaf')) n.push('edafologia');
  return n;
}
var COLS_EXCL = ['ex_pendiente', 'ex_urbano_agua', 'ex_poblado', 'ex_anp', 'ex_laderas'];
var COLS_CLIMA = ['ith', 'ith_medio', 'meses', 'ith_fut', 'ith_medio_fut', 'meses_fut', 'lluvia', 'aridez'];
var COLS_PROD = ['II', 'S', 'S_fut', 'rend_L', 'rend_2045_L', 'perdida_calor_L'];
function colsLocalidad() {
  return ['municipio', 'localidad', 'lat', 'lon', 'nivel', 'potencial_pct', 'potencial_2045_pct', 'aprovechable',
          'n4', 'n3', 'n2', 'n1', 'n0'].concat(COLS_EXCL, nombresCriterios(), COLS_CLIMA, COLS_PROD);
}
function colsValidacion() {
  return ['tipo', 'clase', 'municipio', 'lat', 'lon', 'nivel', 'potencial_pct', 'potencial_2045_pct', 'pendiente']
    .concat(COLS_EXCL, nombresCriterios(), COLS_CLIMA, COLS_PROD);
}
var NOMBRES_NIVEL = ee.List(NIV.map(function (n) { return n.nombre; }));
function num0(f, k) { return ee.Number(ee.Algorithms.If(f.get(k), f.get(k), 0)); }

// Columnas derivadas (servidor). campoPot: 'puntaje_aprov' para areas, 'S' para puntos.
function derivadas(campoPot, campoPotFut) {
  return function (f) {
    var pot = num0(f, campoPot), potF = num0(f, campoPotFut);
    var perd = num0(f, 'ith_medio').subtract(69).multiply(0.41).max(0);
    return f.set({
      potencial_pct: pot.multiply(100), potencial_2045_pct: potF.multiply(100),
      nivel: NOMBRES_NIVEL.get(pot.multiply(4).round().min(4).max(0)),
      rend_L: num0(f, 'S').multiply(YPOT), rend_2045_L: num0(f, 'S_fut').multiply(YPOT),
      perdida_calor_L: perd
    }).setGeometry(null);
  };
}
function limpio(t) { return String(t).replace(/[^A-Za-z0-9]+/g, '_'); }

// CSV de TODAS las localidades del municipio (tarea en Tasks -> Google Drive)
function exportarMunicipio(munFCsel, nombreMun) {
  var locs = locFC.filterBounds(munFCsel.geometry()).map(function (f) {
    var c = f.geometry().centroid(1);
    return ee.Feature(c.buffer(RADIO_KM * 1000), {
      municipio: nombreMun, localidad: f.get(F.lNom),
      lat: c.coordinates().get(1), lon: c.coordinates().get(0)
    });
  });
  // El modelo se calcula solo donde hay localidades (sus radios), no en la sierra vacia del municipio
  var m = modelo(locs.union(100).geometry());
  var tabla = m.pila.reduceRegions({collection: locs, reducer: ee.Reducer.mean(), crs: 'EPSG:6372',
    scale: ESCALA, tileScale: 16}).map(derivadas('puntaje_aprov', 'puntaje_fut_aprov'));
  Export.table.toDrive({collection: tabla, description: 'localidades_' + limpio(nombreMun),
    folder: 'GEE_establos', fileFormat: 'CSV', selectors: colsLocalidad()});
}

// CSV de validacion: establos marcados (clase 1) + puntos al azar (clase 0)
function exportarValidacion() {
  // Acepta la capa de puntos llamada "establos" o, si no le cambiaste el nombre, "geometry"
  var capa = (typeof establos !== 'undefined') ? establos :
             (typeof geometry !== 'undefined') ? geometry : null;
  if (capa === null) return false;
  var pts = (capa instanceof ee.Geometry) ?
    ee.FeatureCollection(ee.List(ee.Geometry(capa).coordinates()).map(function (c) {
      return ee.Feature(ee.Geometry.Point(c)); })) :
    ee.FeatureCollection(capa);
  pts = pts.map(function (f) { return f.set('tipo', 'establo', 'clase', 1); });
  var muns = munFC.filterBounds(pts.geometry());
  var azar = ee.FeatureCollection.randomPoints({region: muns.geometry(), points: N_AZAR, seed: 42})
    .map(function (f) { return f.set('tipo', 'azar', 'clase', 0); });
  var todos = pts.merge(azar).map(function (f) {
    var c = f.geometry().coordinates();
    var mun = ee.Feature(muns.filterBounds(f.geometry()).first());
    return f.set('lat', c.get(1), 'lon', c.get(0), 'municipio', mun.get(F.mNom));
  });
  // El modelo se calcula SOLO alrededor de cada punto (circulos de 1.5 km), no en municipios completos:
  // mucho mas ligero y no cambia el resultado en el punto (el modelo agrega 2 km de margen para vecinos y poblados)
  var region = todos.map(function (f) { return f.buffer(1500); }).union(10).geometry();
  var m = modelo(region);
  var tabla = m.pila.reduceRegions({collection: todos, reducer: ee.Reducer.first(), crs: 'EPSG:6372',
    scale: ESCALA, tileScale: 16}).map(derivadas('S', 'S_fut'));
  Export.table.toDrive({collection: tabla, description: 'validacion_establos',
    folder: 'GEE_establos', fileFormat: 'CSV', selectors: colsValidacion()});
  return true;
}

// Analisis de sensibilidad (uno a la vez): se cambia UN parametro, se recalcula el modelo en los mismos
// establos y puntos al azar de la validacion, y se exporta un CSV por variante (tareas sens_...).
var VARIANTES = [
  {id: 'base',       p: {}},
  {id: 'pend3',      p: {PEND_MAX: 3}},
  {id: 'pend8',      p: {PEND_MAX: 8}},
  {id: 'pobl250',    p: {DIST_POBLADO_M: 250}},
  {id: 'pobl750',    p: {DIST_POBLADO_M: 750}},
  {id: 'acceso30',   p: {ACCESO_MAX_MIN: 30}},
  {id: 'acceso90',   p: {ACCESO_MAX_MIN: 90}},
  {id: 'k_menos20',  p: {K: 0.32}},
  {id: 'k_mas20',    p: {K: 0.48}},
  {id: 'beta_menos20',  p: {BETA: 0.24}},
  {id: 'beta_mas20',    p: {BETA: 0.36}},
  {id: 'gamma_menos20', p: {GAMMA: 0.24}},
  {id: 'gamma_mas20',   p: {GAMMA: 0.36}}
];
function fijar(nombre, v) {
  if (nombre === 'PEND_MAX') PEND_MAX = v;
  else if (nombre === 'DIST_POBLADO_M') DIST_POBLADO_M = v;
  else if (nombre === 'ACCESO_MAX_MIN') ACCESO_MAX_MIN = v;
  else if (nombre === 'K') K = v;
  else if (nombre === 'BETA') BETA = v;
  else if (nombre === 'GAMMA') GAMMA = v;
}
function exportarSensibilidad() {
  var capa = (typeof establos !== 'undefined') ? establos :
             (typeof geometry !== 'undefined') ? geometry : null;
  if (capa === null) return false;
  var pts = (capa instanceof ee.Geometry) ?
    ee.FeatureCollection(ee.List(ee.Geometry(capa).coordinates()).map(function (c) {
      return ee.Feature(ee.Geometry.Point(c)); })) :
    ee.FeatureCollection(capa);
  pts = pts.map(function (f) { return f.set('tipo', 'establo', 'clase', 1); });
  var muns = munFC.filterBounds(pts.geometry());
  var azar = ee.FeatureCollection.randomPoints({region: muns.geometry(), points: N_AZAR, seed: 42})
    .map(function (f) { return f.set('tipo', 'azar', 'clase', 0); });
  var todos = pts.merge(azar).map(function (f) {
    var c = f.geometry().coordinates();
    return f.set('lat', c.get(1), 'lon', c.get(0));
  });
  var region = todos.map(function (f) { return f.buffer(1500); }).union(10).geometry();
  var orig = {PEND_MAX: PEND_MAX, DIST_POBLADO_M: DIST_POBLADO_M, ACCESO_MAX_MIN: ACCESO_MAX_MIN,
              K: K, BETA: BETA, GAMMA: GAMMA};
  VARIANTES.forEach(function (v) {
    Object.keys(v.p).forEach(function (n) { fijar(n, v.p[n]); });
    var m = modelo(region);
    var tabla = m.pila.select(['S', 'S_fut', 'puntaje']).reduceRegions({collection: todos,
      reducer: ee.Reducer.first(), crs: 'EPSG:6372', scale: ESCALA, tileScale: 16})
      .map(function (f) {
        return f.set('variante', v.id, 'S', num0(f, 'S'), 'S_fut', num0(f, 'S_fut'),
                     'potencial_pct', num0(f, 'S').multiply(100)).setGeometry(null);
      });
    Export.table.toDrive({collection: tabla, description: 'sens_' + v.id, folder: 'GEE_establos',
      fileFormat: 'CSV', selectors: ['variante', 'tipo', 'clase', 'lat', 'lon', 'potencial_pct', 'S', 'S_fut']});
    Object.keys(orig).forEach(function (n) { fijar(n, orig[n]); });   // regresa a los valores originales
  });
  return true;
}

// ============================================================================
// 5. INTERFAZ
// ============================================================================
var estadosFC = ee.FeatureCollection(A.estados);
var munFC = ee.FeatureCollection(A.municipios);
var locFC = ee.FeatureCollection(A.localidades);
var F = {};
var actual = null, locsMun = null, regionActual = null;
var NOMBRES_MUN = {};

var panel = ui.Panel({style: {width: '420px', padding: '8px'}});
var selEstado = ui.Select({placeholder: '1. Estado', disabled: true});
var selMun = ui.Select({placeholder: '2. Municipio', disabled: true});
var selLoc = ui.Select({placeholder: '3. Localidad', disabled: true});
var lblEstado = ui.Label('Cargando\u2026', {fontSize: '11px', color: '777777'});
var lblInforme = ui.Label('', {whiteSpace: 'pre-wrap', fontSize: '12px'});

panel.add(ui.Label('SILEC \u2014 Sistema de Idoneidad Lechera y Clim\u00E1tica', {fontWeight: 'bold', fontSize: '17px', margin: '8px 8px 0 8px'}));
panel.add(ui.Label('Sitios potenciales para establos lecheros intensivos en M\u00E9xico', {fontSize: '13px', color: '333333', margin: '2px 8px 6px 8px'}));
panel.add(ui.Label('Modelo: dS/dt = k\u2207\u00B2S + \u03B2\u00B7f(P,E) \u2212 \u03B3\u00B7C_L', {fontSize: '11px', color: '555555'}));
panel.add(selEstado).add(selMun).add(selLoc).add(lblEstado);
panel.add(ui.Label('Potencial para establo', {fontWeight: 'bold', margin: '10px 0 4px 0'}));
panel.add(ui.Thumbnail({
  image: ee.Image.pixelLonLat().select(0),
  params: {bbox: [0, 0, 1, 0.1], dimensions: '360x16', format: 'png', min: 0, max: 1, palette: PALETA},
  style: {stretch: 'horizontal', margin: '0 8px', maxHeight: '22px'}
}));
panel.add(ui.Panel(['0 %', '25 %', '50 %', '75 %', '100 %'].map(function (t) {
  return ui.Label(t, {margin: '0 8px', fontSize: '11px', stretch: 'horizontal', textAlign: 'center'});
}), ui.Panel.Layout.flow('horizontal')));
panel.add(ui.Label('Se colorea el terreno en un radio de ' + RADIO_KM + ' km alrededor de la localidad (contorno negro). Da clic en cualquier color para ver el % y por qu\u00E9.',
  {fontSize: '11px', color: '777777'}));
// --- Descargas ---
var ULTIMO = null;   // ultimo informe de localidad (para su CSV)
var lblDescarga = ui.Label('', {fontSize: '12px', color: '1a73e8'});
var lblAvisoDesc = ui.Label('', {fontSize: '11px', color: '777777', whiteSpace: 'pre-wrap'});
var btnDatos = ui.Button({label: '\uD83D\uDCCA Exportar datos del mapa (CSV, un punto cada 250 m)', disabled: true,
  style: {stretch: 'horizontal'}});
var lblDatos = ui.Label('', {fontSize: '12px', color: '1a73e8'});
var btnPNG = ui.Button({label: '\uD83D\uDDBC Descargar imagen del mapa (PNG)', disabled: true, style: {stretch: 'horizontal'}});
var lblPNG = ui.Label('', {fontSize: '12px', color: '1a73e8'});
function limpiarDescargas() {
  [btnDatos, btnPNG].forEach(function (b) { b.setDisabled(true); });
  [lblDatos, lblPNG].forEach(function (l) { l.setValue(''); l.setUrl(null); });
}
function habilitarDescargas() { [btnDatos, btnPNG].forEach(function (b) { b.setDisabled(false); }); }
function enlace(lbl, texto) {
  return function (url, err) {
    if (err) { lbl.setValue('Error: ' + err); lbl.setUrl(null); return; }
    lbl.setValue(texto); lbl.setUrl(url);
  };
}
var btnCSVLoc = ui.Button({label: '\uD83D\uDCE5 CSV de esta localidad', disabled: true, style: {stretch: 'horizontal'}});
var btnCSVMun = ui.Button({label: '\uD83D\uDCE4 CSV de todas las localidades del municipio', disabled: true,
  style: {stretch: 'horizontal'}});
var btnValid = ui.Button({label: '\u2714 CSV de validaci\u00F3n (establos marcados)', style: {stretch: 'horizontal'}});
var btnSens = ui.Button({label: '\u2696 CSV de sensibilidad (13 tareas)', style: {stretch: 'horizontal'}});
panel.add(ui.Label('Descargas', {fontWeight: 'bold', margin: '10px 0 4px 0'}));
panel.add(btnCSVLoc).add(lblDescarga).add(btnDatos).add(lblDatos).add(btnPNG).add(lblPNG);
if (MODO_INVESTIGADORA) {
  panel.add(ui.Label('Herramientas de investigaci\u00F3n', {fontSize: '11px', color: '999999', margin: '8px 0 0 8px'}));
  panel.add(btnCSVMun).add(btnValid).add(btnSens);
}
panel.add(lblAvisoDesc);

btnCSVLoc.onClick(function () {
  if (!ULTIMO) return;
  var d = ULTIMO.d;
  var pot = d.puntaje_aprov || 0, potF = d.puntaje_fut_aprov || 0;
  var perd = (d.ith_medio && d.ith_medio > 69) ? 0.41 * (d.ith_medio - 69) : 0;
  var fila = {municipio: ULTIMO.mun, localidad: ULTIMO.nombre, lat: ULTIMO.lat, lon: ULTIMO.lon,
    nivel: NIV[Math.min(4, Math.max(0, Math.round(pot * 4)))].nombre,
    potencial_pct: pot * 100, potencial_2045_pct: potF * 100,
    rend_L: YPOT * (d.S || 0), rend_2045_L: YPOT * (d.S_fut || 0), perdida_calor_L: perd};
  Object.keys(d).forEach(function (k) { if (fila[k] === undefined) fila[k] = d[k]; });
  lblDescarga.setValue('Generando enlace\u2026'); lblDescarga.setUrl(null);
  ee.FeatureCollection([ee.Feature(null, fila)]).getDownloadURL('csv', colsLocalidad(),
    'localidad_' + limpio(ULTIMO.nombre), function (url, err) {
      if (err) { lblDescarga.setValue('Error: ' + err); return; }
      lblDescarga.setValue('\u2B07 Clic aqu\u00ED para descargar el CSV'); lblDescarga.setUrl(url);
    });
});
// Datos de todo el radio: un registro por punto, columnas con nombres claros
btnDatos.onClick(function () {
  if (!ULTIMO) return;
  var r = ULTIMO.res, p = r.pila;
  var img = ee.Image.cat(
    ee.Image.pixelLonLat().select(['latitude', 'longitude'], ['lat', 'lon']),
    r.nivel.rename('nivel_actual_0a4'), r.nivelFut.rename('nivel_' + FUT_FIN + '_0a4'),
    p.select('S').unmask(0).multiply(100).rename('potencial_actual_pct'),
    p.select('S_fut').unmask(0).multiply(100).rename('potencial_' + FUT_FIN + '_pct'),
    p.select('S').unmask(0).multiply(YPOT).rename('rendimiento_L_vaca_dia'),
    p.select('S_fut').unmask(0).multiply(YPOT).rename('rendimiento_' + FUT_FIN + '_L_vaca_dia'),
    p.select('aprovechable').rename('terreno_aprovechable_1si_0no'),
    p.select('ith').rename('ITH_max_verano'), p.select('ith_fut').rename('ITH_max_verano_' + FUT_FIN),
    p.select('meses').rename('meses_con_estres'), p.select('meses_fut').rename('meses_con_estres_' + FUT_FIN),
    p.select('D').rename('balance_hidrico_mm'), p.select('lluvia').rename('lluvia_mm'),
    p.select('pendiente').rename('pendiente_pct'), p.select('altitud').rename('altitud_m')
  ).clip(ULTIMO.zona);
  var pts = img.sample({region: ULTIMO.zona, scale: 250, projection: 'EPSG:6372', geometries: false, tileScale: 8});
  lblDatos.setValue('Generando enlace\u2026'); lblDatos.setUrl(null);
  pts.getDownloadURL('csv', null, 'datos_mapa_' + limpio(ULTIMO.nombre),
    enlace(lblDatos, '\u2B07 Clic aqu\u00ED para descargar los datos (CSV)'));
});

// Imagen lista para presentar: imagen de satelite de fondo + potencial semitransparente (como en el mapa)
function fondoSatelite(region) {
  var s2 = ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
    .filterBounds(region).filterDate('2023-01-01', '2024-12-31')
    .filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', 10))
    .select(['B4', 'B3', 'B2']).median();
  return s2.visualize({min: 100, max: 2500, gamma: 1.2});
}
btnPNG.onClick(function () {
  if (!ULTIMO) return;
  var zona = ULTIMO.zona, marco = zona.buffer(1500).bounds();
  var fondo = fondoSatelite(marco);
  var color = ULTIMO.res.continuo.visualize({min: 0, max: 1, palette: PALETA, opacity: OPACIDAD});
  var otras = ee.Image().byte().paint(locFC.filterBounds(zona), 1, 1).visualize({palette: ['ffffff']});
  var borde = ee.Image().byte().paint(ee.FeatureCollection([ee.Feature(zona)]), 1, 3).visualize({palette: ['000000']});
  var punto = ee.Image().byte().paint(ee.FeatureCollection([
      ee.Feature(ee.Geometry.Point([ULTIMO.lon, ULTIMO.lat]).buffer(150))]), 1)
    .visualize({palette: ['ffff00']})
    .blend(ee.Image().byte().paint(ee.FeatureCollection([
      ee.Feature(ee.Geometry.Point([ULTIMO.lon, ULTIMO.lat]).buffer(150))]), 1, 2).visualize({palette: ['000000']}));
  var pic = fondo.blend(color).blend(otras).blend(borde).blend(punto).clip(marco);
  lblPNG.setValue('Generando imagen\u2026'); lblPNG.setUrl(null);
  pic.getThumbURL({region: marco, dimensions: 1400, format: 'png', crs: 'EPSG:3857'},
    enlace(lblPNG, '\u2B07 Clic aqu\u00ED para abrir la imagen (PNG). Rojo 0 % \u2192 verde 100 %'));
});

btnCSVMun.onClick(function () {
  if (!munSelActual) return;
  exportarMunicipio(munSelActual, NOMBRES_MUN[munClaveActual] || 'municipio');
  lblAvisoDesc.setValue('\u2714 Tarea creada. Ve a la pesta\u00F1a Tasks (arriba a la derecha), dale RUN y despu\u00E9s Run.\n' +
    'El CSV queda en tu Google Drive, carpeta GEE_establos.');
});
btnSens.onClick(function () {
  var ok = exportarSensibilidad();
  lblAvisoDesc.setValue(ok ?
    '\u2714 Se crearon 13 tareas "sens_...". Ve a Tasks y dale RUN a cada una (puedes correrlas todas a la vez). ' +
    'Los CSV quedan en Drive, carpeta GEE_establos.' :
    '\u26A0 No encontr\u00E9 los establos marcados (capa "establos" o "geometry").');
});
btnValid.onClick(function () {
  var ok = exportarValidacion();
  lblAvisoDesc.setValue(ok ?
    '\u2714 Tarea de validaci\u00F3n creada. Ve a Tasks y dale RUN. El CSV queda en Drive, carpeta GEE_establos.' :
    '\u26A0 Primero marca los establos con la herramienta \uD83D\uDCCD del mapa (capa "establos" o "geometry") ' +
    'y dale Run de nuevo al script.');
});

panel.add(ui.Label('Informe', {fontWeight: 'bold', margin: '10px 0 4px 0'}));
panel.add(lblInforme);
ui.root.insert(0, panel);

// Etiqueta flotante sobre el mapa (resultado del clic)
var lblFlotante = ui.Label('', {fontSize: '14px', fontWeight: 'bold', margin: '0'});
var panelFlotante = ui.Panel({widgets: [lblFlotante], style: {position: 'top-center', padding: '6px 10px', shown: false}});
Map.add(panelFlotante);

Map.setOptions('HYBRID');
Map.setControlVisibility({scaleControl: true});
Map.setCenter(-102, 23.5, 5);
Map.style().set('cursor', 'crosshair');

var capaLoc = ui.Map.Layer(ee.Image(), {}, 'Localidad seleccionada', true);
var capaClic = ui.Map.Layer(ee.Image(), {}, 'Punto consultado', true);

// 5.1 Revisar assets, detectar campos y cargar estados
// Se revisa cada asset por separado (ee.data.getAsset). Asi la App publica funciona
// sin permiso para listar la carpeta del proyecto: basta con que cada asset sea publico.
var CLAVES = Object.keys(A), PENDIENTES = CLAVES.length;
CLAVES.forEach(function (k) {
  ee.data.getAsset(A[k], function (info, errA) {
    if (info && !errA) { EXISTE[A[k]] = true; }
    PENDIENTES -= 1;
    if (PENDIENTES === 0) revisarAssets();
  });
});

function revisarAssets() {
  var faltanA = CLAVES.filter(function (k) { return !hay(k); });
  if (faltanA.length) print('\u26A0 Shapes no encontrados o sin permiso de lectura (se omiten):',
    faltanA.map(function (k) { return k + ' \u2192 ' + A[k]; }));
  var oblig = ['estados', 'municipios', 'localidades'].filter(function (k) { return !hay(k); });
  if (oblig.length) {
    lblEstado.setValue('No pude leer los shapes obligatorios: ' + oblig.join(', ') +
      '. Si eres la autora, comp\u00E1rtelos como p\u00FAblicos ("Anyone can read").');
    return;
  }
  if (hay('clima')) {
    CLIMA = ee.Image(A.clima).resample('bilinear');
    print('\u2714 Usando el clima precalculado:', A.clima);
  } else {
    CLIMA = calcularClima().reproject(PROY_CLIMA).resample('bilinear');
    if (MODO_INVESTIGADORA) exportarClima();   // en la App publica no se crean tareas
    print('\u2139 Clima calculado al vuelo. En la pesta\u00F1a Tasks apareci\u00F3 "clima_establos_mx_v2": dale RUN una vez ' +
          'y la app ser\u00E1 m\u00E1s r\u00E1pida.');
  }
  iniciar();
}

function iniciar() {
  ee.Dictionary({
    e: estadosFC.first().propertyNames(), m: munFC.first().propertyNames(), l: locFC.first().propertyNames()
  }).evaluate(function (p, err) {
    if (err) { lblEstado.setValue('Error leyendo los shapes: ' + err); return; }
    F.eEnt = buscarCampo(p.e, ['CVE_ENT', 'CVE_EDO', 'CVEGEO']);
    F.eNom = buscarCampo(p.e, ['NOMGEO', 'NOM_ENT', 'NOMBRE', 'ENTIDAD', 'NOM_EDO']);
    F.mEnt = buscarCampo(p.m, ['CVE_ENT']);
    F.mMun = buscarCampo(p.m, ['CVE_MUN']);
    F.mGeo = buscarCampo(p.m, ['CVEGEO', 'CVE_MUNI']);
    F.mNom = buscarCampo(p.m, ['NOMGEO', 'NOM_MUN', 'NOMBRE', 'MUNICIPIO']);
    F.lNom = buscarCampo(p.l, ['NOMGEO', 'NOM_LOC', 'NOMLOC', 'NOMBRE', 'LOCALIDAD', 'NOM_LOCALI']);
    if (!F.lNom) {
      var cand = p.l.filter(function (x) { return x.toUpperCase().indexOf('NOM') >= 0 &&
        x.toUpperCase().indexOf('ENT') < 0 && x.toUpperCase().indexOf('MUN') < 0; });
      F.lNom = cand.length ? cand[0] : null;
    }
    var faltan = Object.keys(F).filter(function (k) { return F[k] === null && k !== 'lNom'; })
      .filter(function (k) { return !((k === 'mEnt' || k === 'mMun') && F.mGeo); })
      .filter(function (k) { return k !== 'mGeo' || !(F.mEnt && F.mMun); });
    if (faltan.length) {
      print('Campos disponibles:', p);
      lblEstado.setValue('No encontr\u00E9 los campos: ' + faltan.join(', ') + '. Revisa la Consola.');
      return;
    }
    var est = estadosFC.map(function (f) { return f.set('ent', aNumero(f.get(F.eEnt))); });
    est.aggregate_array(F.eNom).zip(est.aggregate_array('ent')).evaluate(function (l) {
      l.sort(function (a, b) { return a[0] < b[0] ? -1 : 1; });
      selEstado.items().reset(l.map(function (x) { return {label: x[0], value: x[1]}; }));
      selEstado.setDisabled(false);
      lblEstado.setValue('Listo. Elige un estado.');
    });
  });
}

function munConClave() {
  return munFC.map(function (f) {
    var ent = F.mEnt ? aNumero(f.get(F.mEnt)) : aNumero(ee.String(f.get(F.mGeo)).slice(0, 2));
    var mun = F.mMun ? aNumero(f.get(F.mMun)) : aNumero(ee.String(f.get(F.mGeo)).slice(2, 5));
    return f.set('ent', ent, 'clave', ent.multiply(1000).add(mun));
  });
}

// 5.2 Estado
selEstado.onChange(function (ent) {
  if (ent === null) return;
  selMun.items().reset([]); selMun.setDisabled(true);
  selLoc.items().reset([]); selLoc.setDisabled(true);
  lblInforme.setValue(''); lblEstado.setValue('Cargando municipios\u2026');
  var m = munConClave().filter(ee.Filter.eq('ent', ent));
  Map.centerObject(m, 7);
  m.aggregate_array(F.mNom).zip(m.aggregate_array('clave')).evaluate(function (l) {
    l.sort(function (a, b) { return a[0] < b[0] ? -1 : 1; });
    l.forEach(function (x) { NOMBRES_MUN[x[1]] = x[0]; });
    selMun.items().reset(l.map(function (x) { return {label: x[0], value: x[1]}; }));
    selMun.setDisabled(false);
    lblEstado.setValue('Elige un municipio.');
  });
});

// 5.3 Municipio -> contorno y lista de localidades
var munSelActual = null, munClaveActual = null;
selMun.onChange(function (clave) {
  if (clave === null) return;
  selLoc.items().reset([]); selLoc.setDisabled(true);
  panelFlotante.style().set('shown', false);
  actual = null;
  munSelActual = munConClave().filter(ee.Filter.eq('clave', clave));
  munClaveActual = clave;
  btnCSVMun.setDisabled(false); btnCSVLoc.setDisabled(true); ULTIMO = null; limpiarDescargas();
  lblDescarga.setValue(''); lblAvisoDesc.setValue('');
  var region = munSelActual.geometry();
  Map.centerObject(munSelActual, 10);
  locsMun = locFC.filterBounds(region);

  Map.layers().reset([]);
  Map.addLayer(ee.Image().byte().paint(munSelActual, 1, 3), {palette: ['000000']}, 'L\u00EDmite municipal', true);
  Map.addLayer(locsMun.style({color: 'ffffff', pointSize: 2, width: 1, fillColor: '00000000'}), {}, 'Localidades', true);
  lblInforme.setValue('');
  if (!F.lNom) { lblEstado.setValue('No encontr\u00E9 el campo de nombre de localidad (ver Consola).'); return; }
  lblEstado.setValue('Cargando localidades\u2026');
  locsMun.aggregate_array(F.lNom).distinct().sort().evaluate(function (n) {
    selLoc.items().reset(n);
    selLoc.setDisabled(false);
    lblEstado.setValue('Elige una localidad.');
  });
});

// 5.4 Localidad -> se calcula el modelo SOLO en su radio y se colorea esa zona
selLoc.onChange(function (nombre) {
  if (nombre === null || locsMun === null) return;
  var loc = ee.Feature(locsMun.filter(ee.Filter.eq(F.lNom, nombre)).first());
  var g = loc.geometry();
  var zona = g.buffer(RADIO_KM * 1000);
  regionActual = zona;
  Map.centerObject(zona, 12);

  actual = modelo(zona);

  Map.layers().reset([]);
  Map.addLayer(ee.Image().byte().paint(munSelActual, 1, 2), {palette: ['555555']}, 'L\u00EDmite municipal', true);
  Map.addLayer(fcOpt('subcuencas').filterBounds(zona).style({color: '00ffff', width: 1, fillColor: '00000000'}),
    {}, 'Subcuencas (CNA)', false);
  Map.addLayer(actual.II, {min: 0, max: 1, palette: PALETA}, '\u00CDndice de idoneidad II', false);
  Map.addLayer(actual.nivel, {min: 0, max: 4, palette: PALETA}, 'Potencial en 5 clases', false, OPACIDAD);
  Map.addLayer(actual.continuoFut, {min: 0, max: 1, palette: PALETA},
    'Potencial en ' + FUT_FIN + ' (' + ESCENARIO + ')', false, OPACIDAD);
  Map.addLayer(actual.continuo, {min: 0, max: 1, palette: PALETA}, 'Potencial actual', true, OPACIDAD);
  Map.addLayer(locFC.filterBounds(zona).style({color: 'ffffff', pointSize: 2, width: 1, fillColor: '00000000'}),
    {}, 'Otras localidades', true);
  // Delimitacion en negro: radio analizado + la localidad (punto o poligono)
  Map.addLayer(ee.FeatureCollection([
    ee.Feature(zona).set('style', {color: '000000', width: 3, fillColor: '00000000'}),
    ee.Feature(g).set('style', {color: '000000', width: 3, pointSize: 9, pointShape: 'diamond', fillColor: 'ffff00'})
  ]).style({styleProperty: 'style'}), {}, 'Localidad y radio analizado', true);
  capaClic.setEeObject(ee.Image());
  Map.layers().add(capaClic);

  panelFlotante.style().set('shown', true);
  lblFlotante.setValue('\uD83D\uDCCD ' + nombre + ' \u2014 calculando\u2026');
  lblEstado.setValue('Calculando el modelo para la localidad\u2026');
  lblInforme.setValue('Preparando el informe de la localidad\u2026');
  btnCSVLoc.setDisabled(true); ULTIMO = null; lblDescarga.setValue(''); limpiarDescargas();
  ee.Dictionary({
    d: actual.pila.reduceRegion({reducer: ee.Reducer.mean(), geometry: zona, crs: 'EPSG:6372',
      scale: ESCALA, maxPixels: 1e9, tileScale: 16}),
    c: g.centroid(1).coordinates()
  }).evaluate(function (r, err) {
      if (err) { lblInforme.setValue('Error: ' + err); lblFlotante.setValue('Error'); return; }
      var d = r.d;
      ULTIMO = {d: d, nombre: nombre, mun: NOMBRES_MUN[munClaveActual] || '', lat: r.c[1], lon: r.c[0],
        zona: zona, res: actual};
      btnCSVLoc.setDisabled(false); habilitarDescargas();
      var niv = (!d.aprovechable || d.aprovechable < 0.02 || d.puntaje_aprov === null) ? 0 : Math.round(d.puntaje_aprov * 4);
      lblFlotante.setValue('\uD83D\uDCCD ' + nombre + ' \u2014 ' + NIV[niv].emoji + ' ' + NIV[niv].nombre);
      lblEstado.setValue('Listo. Da clic en cualquier color para ver el % y por qu\u00E9.');
      lblInforme.setValue(informe(d, 'INFORME DE LA LOCALIDAD: ' + nombre.toUpperCase() +
        '\n(terreno en un radio de ' + RADIO_KM + ' km)', false));
    });
});

// 5.5 Clic en cualquier punto: % sobre el mapa + explicacion en el panel
Map.onClick(function (c) {
  if (actual === null) return;
  var p = ee.Geometry.Point([c.lon, c.lat]);
  capaClic.setEeObject(ee.FeatureCollection([ee.Feature(p)])
    .style({color: '000000', pointSize: 6, pointShape: 'circle', fillColor: 'ffffffcc', width: 2}));
  panelFlotante.style().set('shown', true);
  lblFlotante.setValue('Consultando\u2026');
  lblInforme.setValue('Consultando el punto\u2026');
  actual.pila.reduceRegion({reducer: ee.Reducer.first(), geometry: p, crs: 'EPSG:6372', scale: ESCALA})
    .evaluate(function (d, err) {
      if (err) { lblInforme.setValue('Error: ' + err); lblFlotante.setValue('Error'); return; }
      if (d.puntaje === null) {
        lblFlotante.setValue('Fuera del \u00E1rea analizada');
        lblInforme.setValue('El punto est\u00E1 fuera del radio de ' + RADIO_KM + ' km de la localidad.'); return;
      }
      var s = (d.S === null || d.S === undefined) ? 0 : d.S;
      var niv = Math.round((d.puntaje || 0) * 4);
      lblFlotante.setValue(NIV[niv].emoji + ' Potencial aqu\u00ED: ' + Math.round(s * 100) + ' %');
      var t = 'PUNTO (' + c.lat.toFixed(4) + ', ' + c.lon.toFixed(4) + ')\n' +
        'Pendiente: ' + (d.pendiente === null ? 'n/d' : d.pendiente.toFixed(1) + ' %') +
        ' \u00B7 Altitud: ' + (d.altitud === null ? 'n/d' : Math.round(d.altitud) + ' m');
      lblInforme.setValue(informe(d, t, true));
    });
});
