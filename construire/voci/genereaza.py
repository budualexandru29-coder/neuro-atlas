"""Înregistrează vocea naratorului cu Gemini, pornind de la date/voce/texte.json.

    GEMINI_API_KEY=... python3 construire/voci/genereaza.py [--limita N]

Cheia se citește doar din variabila de mediu și nu se scrie nicăieri. Rezultatul: date/voce/<id>.mp3 și date/voce/index.json, {id: secunde}.
Se poate opri și relua oricând: o replică deja înregistrată nu se mai cere. Când un model își atinge limita zilnică, se trece la următorul; după ultimul, scriptul se oprește cu ce a făcut.
Documentația: https://ai.google.dev/gemini-api/docs/speech-generation. Are nevoie de ffmpeg.
"""
import base64, json, os, re, subprocess, sys, threading, time, urllib.error, urllib.request
from concurrent.futures import ThreadPoolExecutor
VOCE = os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../date/voce')
API = os.environ.get('GEMINI_API_URL', 'https://generativelanguage.googleapis.com/v1beta/interactions')
CHEIE = os.environ.get('GEMINI_API_KEY', '').strip()
# fiecare model are limita lui zilnică; se trece la următorul când limita e atinsă, modelul nu mai există sau refuză cererile. Vocea (Charon) rămâne aceeași
MODELE = ['gemini-3.8-flash-tts', 'gemini-3.8-flash-lite-tts', 'gemini-3.1-flash-tts-preview', 'gemini-2.5-pro-preview-tts', 'gemini-2.5-flash-preview-tts']
NARATOR = os.environ.get('VOCE_GEMINI') or 'Charon'
STIL = 'Romanian narrator of a calm science documentary. Unhurried pace, clear diction of anatomical and pharmacological terms, warm and natural, no theatrics.'
MINUTE, FIRE = float(os.environ.get('MINUTE', 45)), 3
oprit, lacat, start = threading.Event(), threading.Lock(), time.time(); model = [0]; refuzate = {}; facute = {}


def alt_model(m, motiv, c=0):
    with lacat:
        if model[0] != m: return
        if m + 1 < len(MODELE): model[0] += 1; print(f'{MODELE[m]}: {motiv}. Trec la {MODELE[m + 1]}.', flush=True); return
    opreste(f'{MODELE[m]}: {motiv}. Nu mai este alt model, restul se face la următoarea rulare.', c)


def cere(text):
    """WAV pentru o replică sau None dacă trebuie să ne oprim."""
    asteapta = 5
    for _ in range(8 + len(MODELE)):
        if oprit.is_set(): return None
        m = model[0]
        parte = {'type': 'text', 'text': text}
        if MODELE[m].startswith('gemini-3.8'): parte['annotations'] = [{'type': 'speech_metadata', 'style': STIL}]  # modelele mai vechi nu acceptă stilul separat, iar pus în text l-ar putea citi cu voce tare
        corp = {'model': MODELE[m], 'input': [{'type': 'user_input', 'content': [parte]}],
                'response_format': {'type': 'audio'}, 'generation_config': {'speech_config': [{'voice': NARATOR}]}}
        try:
            r = json.load(urllib.request.urlopen(urllib.request.Request(API, json.dumps(corp).encode(), {'x-goog-api-key': CHEIE, 'Content-Type': 'application/json'}), timeout=120))
            a = [c['data'] for s in r.get('steps', []) if s.get('type') == 'model_output' for c in s.get('content', []) if c.get('type') == 'audio' and c.get('data')]
            if a: facute[MODELE[m]] = facute.get(MODELE[m], 0) + 1
            if a: return base64.b64decode(a[-1])
            motiv = 'răspuns fără sunet'
        except urllib.error.HTTPError as e:
            t = e.read().decode(errors='replace'); motiv = f'HTTP {e.code}'
            if e.code in (401, 403) or 'API_KEY_INVALID' in t or 'API key not valid' in t: opreste('Cheia nu este acceptată de Google. Verific-o în Google AI Studio.', 1); return None
            if e.code == 404: alt_model(m, 'modelul nu există'); continue
            if e.code == 429:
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
    if not CHEIE: print('::notice::Lipsește cheia GEMINI_API_KEY. Simulatoarele folosesc vocea dispozitivului.'); return 0
    replici = dict(json.load(open(f'{VOCE}/texte.json')).values()); fi = f'{VOCE}/index.json'; gata = json.load(open(fi)) if os.path.exists(fi) else {}
    gata = {k: v for k, v in gata.items() if k in replici and os.path.exists(f'{VOCE}/{k}.mp3')}
    for f in os.listdir(VOCE):
        if f.endswith(('.mp3', '.tmp')) and f[:-4] not in gata: os.remove(f'{VOCE}/{f}')
    lipsa = [k for k in replici if k not in gata]
    if '--limita' in sys.argv: lipsa = lipsa[:int(sys.argv[sys.argv.index('--limita') + 1])]
    print(f'{len(gata)} replici gata, {len(lipsa)} de înregistrat, vocea {NARATOR}.')

    def scrie(): json.dump(dict(sorted(gata.items())), open(fi, 'w'), indent=0)

    def una(k):
        if time.time() - start > MINUTE * 60: opreste('Timpul rulării s-a terminat. Restul se face la următoarea rulare.')
        asteptat, cale = len(replici[k]) / 13.5, f'{VOCE}/{k}.mp3'
        for incercare in range(2):
            if not (w := cere(replici[k])): return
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
            gata[k] = d
            if len(gata) % 20 == 0: scrie(); print(len(gata), 'din', len(replici), flush=True)
    with ThreadPoolExecutor(FIRE) as ex: list(ex.map(una, lipsa))
    scrie(); print(f'{len(gata)} din {len(replici)} replici, {sum(gata.values()) / 60:.1f} minute.', facute); return cod[0]


if __name__ == '__main__': sys.exit(main())
