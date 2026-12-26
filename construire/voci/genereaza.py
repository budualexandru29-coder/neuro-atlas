"""Înregistrează vocea naratorului cu Gemini sau cu Inworld, pornind de la date/voce/texte.json.

    GEMINI_API_KEY=... python3 construire/voci/genereaza.py [--proba | --toate] [--limita N]
    MOTOR=inworld INWORLD_API_KEY=... python3 construire/voci/genereaza.py [--proba | --toate] [--limita N]

--proba înregistrează aceleași trei replici cu fiecare ton (TONURI sau STILURI) în dosarul BRUT și nu atinge atlasul. --toate înlocuiește pe rând și replicile făcute cu altă voce;
cele făcute cu vocea cerută sunt ținute minte în date/voce/facute-cu.json, deci o rulare întreruptă se reia de unde a rămas.
VOCE_GEMINI poate fi o voce din catalog (Charon) sau o voce proprie din AI Studio (voice_...), din același proiect cu cheia.

Cheia se citește doar din variabila de mediu și nu se scrie nicăieri. Rezultatul: date/voce/<id>.mp3 și date/voce/index.json, {id: secunde}.
Se poate opri și relua oricând: o replică deja înregistrată nu se mai cere. Când un model își atinge limita zilnică, se trece la următorul; după ultimul, scriptul se oprește cu ce a făcut.
Documentația: https://ai.google.dev/gemini-api/docs/speech-generation și https://docs.inworld.ai/api-reference/ttsAPI/texttospeech/synthesize-speech. Are nevoie de ffmpeg.
"""
import base64, json, os, re, subprocess, sys, threading, time, urllib.error, urllib.parse, urllib.request
from concurrent.futures import ThreadPoolExecutor
VOCE = os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../date/voce')
API = os.environ.get('GEMINI_API_URL', 'https://generativelanguage.googleapis.com/v1beta/interactions')
MOTOR = os.environ.get('MOTOR') or 'gemini'
CHEIE = os.environ.get('INWORLD_API_KEY' if MOTOR == 'inworld' else 'GEMINI_API_KEY', '').strip().removeprefix('Basic ').strip()
INWORLD = os.environ.get('INWORLD_API_URL', 'https://api.inworld.ai')
MODEL_INWORLD, VOCE_INWORLD = 'inworld-tts-2', os.environ.get('VOCE_INWORLD') or 'Alex'
# fiecare model are limita lui zilnică; se trece la următorul când limita e atinsă, modelul nu mai există sau refuză cererile. Vocea (Charon) rămâne aceeași
MODELE = ['gemini-3.8-flash-tts', 'gemini-3.8-flash-lite-tts', 'gemini-3.1-flash-tts-preview', 'gemini-2.5-pro-preview-tts', 'gemini-2.5-flash-preview-tts']
NARATOR = os.environ.get('VOCE_GEMINI') or 'Charon'
PROPRIE = NARATOR.startswith('voice_')
if PROPRIE: MODELE = MODELE[:2]  # vocile proprii merg doar cu modelele 3.8 (https://ai.google.dev/gemini-api/docs/voice-design)
STILURI = {'documentar': 'Calm, confident science documentary presenter speaking Romanian. Steady moderate pace, natural intonation, clear diction of anatomical and pharmacological terms.', 'fara-stil': ''}
STIL = STILURI['documentar'] if PROPRIE else 'Romanian narrator of a calm science documentary. Unhurried pace, clear diction of anatomical and pharmacological terms, warm and natural, no theatrics.'
MINUTE, FIRE = float(os.environ.get('MINUTE', 45)), 3
oprit, lacat, start = threading.Event(), threading.Lock(), time.time(); NARATOR_ID = [None]; model = [0]; refuzate = {}; facute = {}; jetoane = [0]; refuz429 = [0]


def inworld(cale, corp=None):
    return json.load(urllib.request.urlopen(urllib.request.Request(INWORLD + cale, json.dumps(corp).encode() if corp else None, {'Authorization': 'Basic ' + CHEIE, 'Content-Type': 'application/json'}), timeout=120))


def voce_inworld():
    """voiceId al vocii proprii cu numele cerut. Catalogul Inworld are și el o voce Alex, deci vocile de sistem nu se iau în seamă."""
    voci, pagina = {}, ''
    while True:
        r = inworld('/voices/v1/voices?' + urllib.parse.urlencode({'pageSize': 200, 'filter': 'source != "SYSTEM"', **({'pageToken': pagina} if pagina else {})}))
        voci.update({v['voiceId']: v for v in r.get('voices', []) if v.get('source') != 'SYSTEM'}); pagina = r.get('nextPageToken')
        if not pagina: break
    ale = [k for k, v in voci.items() if v.get('displayName', '').strip().casefold() == VOCE_INWORLD.casefold()]
    if len(ale) == 1: v = voci[ale[0]]; print('Vocea:', v.get('source'), v.get('languageCode'), v.get('promptLanguages')); return ale[0]
    # jurnalul rulării este public, deci numele celorlalte voci nu se scriu
    print(f'::error::{len(ale)} voci proprii cu numele {VOCE_INWORLD} în spațiul de lucru al cheii, din {len(voci)} voci proprii. Trebuie să fie exact una.'); return None


# tonul naratorului: instrucțiunea se scrie în engleză, fără virgule, și nu se rostește (https://docs.inworld.ai/tts/capabilities/steering)
TONURI = {'documentar-calm': ('BALANCED', 'narrate like a calm and confident science documentary presenter with a steady clear voice and natural intonation at a moderate pace', 1.0),
          'documentar-sobru': ('BALANCED', 'speak in a composed matter of fact tone with a firm voice and subtle natural intonation at a moderate pace', 1.0)}  # al treilea număr este viteza
TON = os.environ.get('TON') or 'documentar-calm'
PRONUNTIE = dict(l.strip().split('|') for l in open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'pronuntie.txt')) if l.strip() and l[0] != '#')
def cu_pronuntie(text):
    """Pune pronunția scrisă fonetic la cuvintele din pronuntie.txt (https://docs.inworld.ai/tts/capabilities/custom-pronunciation)."""
    return re.sub(r'[^\W\d_]+', lambda m: f'<phoneme ph="{PRONUNTIE[m[0].lower()]}">{m[0]}</phoneme>' if m[0].lower() in PRONUNTIE else m[0], text)


def cere_inworld(text, ton=TON):
    mod, stil, viteza = TONURI[ton]
    asteapta = 3
    for _ in range(7):
        if oprit.is_set(): return None
        try:
            r = inworld('/tts/v1/voice', {'text': f'[{stil}] {cu_pronuntie(text)}', 'voiceId': NARATOR_ID[0], 'modelId': MODEL_INWORLD, 'language': 'ro-RO', 'deliveryMode': mod, 'audioConfig': {'audioEncoding': 'WAV', 'sampleRateHertz': 24000, 'speakingRate': viteza}})
            if a := r.get('audioContent'): facute[MODEL_INWORLD] = facute.get(MODEL_INWORLD, 0) + 1; return base64.b64decode(a)
            motiv = 'răspuns fără sunet'
        except urllib.error.HTTPError as e:
            t = e.read().decode(errors='replace'); motiv = f'HTTP {e.code}'
            if e.code in (401, 403): opreste('Cheia nu este acceptată de Inworld sau nu are drept de sinteză vocală.', 1); return None
            if e.code == 402 or re.search(r'credit|quota|billing|balance', t, re.I): opreste('Contul Inworld nu mai are credit. Restul se face la următoarea rulare.', 1); return None
            if e.code in (400, 404): opreste(f'Inworld refuză cererea ({e.code}): {t[:300]}', 1); return None
        except (OSError, ValueError) as e: motiv = type(e).__name__
        oprit.wait(asteapta); asteapta = min(60, asteapta * 2)
    print('Renunț la o replică:', motiv); return None


def alt_model(m, motiv, c=0):
    with lacat:
        if model[0] != m: return
        if m + 1 < len(MODELE): model[0] += 1; print(f'{MODELE[m]}: {motiv}. Trec la {MODELE[m + 1]}.', flush=True); return
    opreste(f'{MODELE[m]}: {motiv}. Nu mai este alt model, restul se face la următoarea rulare.', c)


def cere(text, stil=STIL):
    """WAV pentru o replică sau None dacă trebuie să ne oprim."""
    asteapta = 5
    for _ in range(8 + len(MODELE)):
        if oprit.is_set(): return None
        m = model[0]
        parte = {'type': 'text', 'text': text}
        if stil and MODELE[m].startswith('gemini-3.8'): parte['annotations'] = [{'type': 'speech_metadata', 'style': stil}]  # modelele mai vechi nu acceptă stilul separat, iar pus în text l-ar putea citi cu voce tare
        corp = {'model': MODELE[m], 'input': [{'type': 'user_input', 'content': [parte]}],
                'response_format': {'type': 'audio'}, 'generation_config': {'speech_config': [{'voice': NARATOR}]}}
        try:
            r = json.load(urllib.request.urlopen(urllib.request.Request(API, json.dumps(corp).encode(), {'x-goog-api-key': CHEIE, 'Content-Type': 'application/json'}), timeout=120))
            a = [c['data'] for s in r.get('steps', []) if s.get('type') == 'model_output' for c in s.get('content', []) if c.get('type') == 'audio' and c.get('data')]
            if a:
                facute[MODELE[m]] = facute.get(MODELE[m], 0) + 1
                with lacat: jetoane[0] += (r.get('usage') or {}).get('total_output_tokens') or 0
                return base64.b64decode(a[-1])
            motiv = 'răspuns fără sunet'
        except urllib.error.HTTPError as e:
            t = e.read().decode(errors='replace'); motiv = f'HTTP {e.code}'
            if e.code in (401, 403) or 'API_KEY_INVALID' in t or 'API key not valid' in t: opreste('Cheia nu este acceptată de Google. Verific-o în Google AI Studio.', 1); return None
            if e.code == 404: alt_model(m, 'modelul nu există'); continue
            if e.code == 429:
                if refuz429[0] < 2: refuz429[0] += 1; print('Limită Google:', MODELE[m], t[:600], flush=True)
                if re.search(r'per.?day', t, re.I): alt_model(m, 'limita zilnică este atinsă'); continue
                if d := re.search(r'"retryDelay":\s*"(\d+)', t): asteapta = max(asteapta, int(d[1]) + 1)
            elif e.code == 400:
                print('Cerere refuzată:', MODELE[m], t[:300]); refuzate[m] = refuzate.get(m, 0) + 1
                if refuzate[m] < 3: return None
                alt_model(m, 'refuză cererile', 1); continue
        except (OSError, ValueError) as e: motiv = type(e).__name__
        oprit.wait(asteapta); asteapta = min(70, asteapta * 2)
    print('Renunț la o replică:', motiv); return None


cod = [0]
def opreste(mesaj, c=0):
    with lacat:
        if oprit.is_set(): return
        oprit.set(); cod[0] = c; print(mesaj)


def pastreaza(k, wav):
    """O generare se plătește, deci sunetul care nu ajunge în atlas se păstrează; fluxul din GitHub îl oferă la descărcare."""
    d = os.environ.get('BRUT', '/tmp/voci-brut'); os.makedirs(d, exist_ok=True); open(f'{d}/{k}-{time.time_ns()}.' + ('wav' if wav[:4] == b'RIFF' else 'pcm'), 'wb').write(wav)


def mp3(wav, cale):
    """Taie liniștea de la capete, aduce volumul la același nivel și întoarce durata."""
    taie = 'silenceremove=start_periods=1:start_threshold=-50dB:start_silence=0.08,areverse,silenceremove=start_periods=1:start_threshold=-50dB:start_silence=0.15,areverse,loudnorm=I=-18:TP=-2'
    brut = [] if wav[:4] == b'RIFF' else ['-f', 's16le', '-ar', '24000', '-ac', '1']  # modelele mai vechi trimit sunetul fără antet
    subprocess.run(['ffmpeg', '-v', 'error', '-y', *brut, '-i', '-', '-af', taie, '-ac', '1', '-ar', '24000', '-b:a', '48k', '-f', 'mp3', cale + '.tmp'], input=wav, check=True)
    d = float(subprocess.run(['ffprobe', '-v', 'error', '-show_entries', 'format=duration', '-of', 'csv=p=0', cale + '.tmp'], capture_output=True, text=True, check=True).stdout); return round(d, 2)


def main():
    proba, toate = '--proba' in sys.argv, '--toate' in sys.argv
    if not CHEIE: print(f'::notice::Lipsește cheia pentru {MOTOR}. Simulatoarele folosesc vocea dispozitivului.'); return 0
    replici = dict(json.load(open(f'{VOCE}/texte.json')).values()); fi = f'{VOCE}/index.json'; gata = json.load(open(fi)) if os.path.exists(fi) else {}
    gata = {k: v for k, v in gata.items() if k in replici and os.path.exists(f'{VOCE}/{k}.mp3')}
    if MOTOR == 'inworld':
        try: NARATOR_ID[0] = voce_inworld()
        except urllib.error.HTTPError as e: print(f'::error::Lista de voci Inworld nu poate fi citită: HTTP {e.code}. Cheia are nevoie de drept de citire pentru voci și de sinteză.'); return 1
        if not NARATOR_ID[0]: return 1
    voce = VOCE_INWORLD if MOTOR == 'inworld' else NARATOR
    fw = f'{VOCE}/facute-cu.json'; stiute = json.load(open(fw)) if os.path.exists(fw) else {}; cu_vocea = {k for k in stiute.get(voce, []) if k in gata}
    if proba:
        dosar = os.environ.get('BRUT', '/tmp/voci-brut') + '/proba'; os.makedirs(dosar, exist_ok=True); lipsa, auzite = [], set()
        for _ in range(3):  # de fiecare dată replica scurtă cu cele mai multe cuvinte grele încă neauzite
            grele = lambda k: {w for w in re.findall(r'[^\W\d_]+', replici[k].lower()) if w in PRONUNTIE}
            k = max((k for k in replici if k not in lipsa and len(replici[k]) < 220), key=lambda k: ('mesageri' in grele(k) - auzite, len(grele(k) - auzite))); lipsa.append(k); auzite |= grele(k)
        lipsa = [(t, k) for t in (TONURI if MOTOR == 'inworld' else STILURI) for k in lipsa]
    else:
        dosar = VOCE
        for f in os.listdir(VOCE):
            if f.endswith(('.mp3', '.tmp')) and f[:-4] not in gata: os.remove(f'{VOCE}/{f}')
        lipsa = [k for k in replici if k not in (cu_vocea if toate else gata)]
    if '--limita' in sys.argv: lipsa = lipsa[:int(sys.argv[sys.argv.index('--limita') + 1])]
    print(f'{len(gata)} replici gata, {len(lipsa)} de înregistrat, vocea {voce} ({MOTOR}).')

    def scrie():
        if proba: return
        json.dump(dict(sorted(gata.items())), open(fi, 'w'), indent=0)
        json.dump({v: l for v, l in {**{v: sorted(set(l) & gata.keys() - noi_id) for v, l in stiute.items()}, voce: sorted(cu_vocea)}.items() if l}, open(fw, 'w'), indent=0)

    noi, noi_id = [0], set()

    def una(k):
        ton, k = k if proba else (TON, k)
        if time.time() - start > MINUTE * 60: opreste('Timpul rulării s-a terminat. Restul se face la următoarea rulare.')
        asteptat, cale = len(replici[k]) / 13.5, f'{dosar}/{ton + "-" if proba else ""}{k}.mp3'
        for incercare in range(2):
            if not (w := cere_inworld(replici[k], ton) if MOTOR == 'inworld' else cere(replici[k], STILURI[ton] if proba else STIL)): return
            try: d = mp3(w, cale)
            except (subprocess.CalledProcessError, ValueError): pastreaza(k, w); opreste('Sunetul primit nu poate fi convertit; mă opresc ca să nu consum limita zilnică.', 1); return
            if not .4 * asteptat < d < 2.5 * asteptat + 2: pastreaza(k, w)
            if .4 * asteptat < d < 2.5 * asteptat + 2: break  # o înregistrare trunchiată sau cu text în plus se cere din nou
        else:
            print('Durată neobișnuită, las pentru altă rulare:', replici[k][:60])
            if os.path.exists(cale + '.tmp'): os.remove(cale + '.tmp')
            return
        os.replace(cale + '.tmp', cale)
        with lacat:
            if proba: print('Probă:', ton, d, 's:', replici[k], flush=True); return
            gata[k] = d; noi[0] += 1; cu_vocea.add(k); noi_id.add(k)
            if noi[0] % 20 == 0: scrie(); print(noi[0], 'din', len(lipsa), flush=True)
    with ThreadPoolExecutor(FIRE) as ex: list(ex.map(una, lipsa))
    scrie(); print(f'{len(gata)} din {len(replici)} replici, {sum(gata.values()) / 60:.1f} minute.', facute, f'jetoane de sunet: {jetoane[0]}'); return cod[0]


if __name__ == '__main__': sys.exit(main())
