#include <iostream>
#include <vector>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <map>
#include <algorithm>
#include <numeric>
#include <cmath>
#include <utility>
#include <fstream>
#include <chrono>
#include <cstdlib>
#include <ctime>
using namespace std;

vector<pair<string,int>> extractSeeds(const string& sequence, const string& seedPattern){
    vector<pair<string,int>> v_output;
    int len_seq = sequence.size();
    int len_seed = seedPattern.size();
    if (len_seed > len_seq) return v_output;
    for(int i = 0; i < len_seq - (len_seed - 1); i++){
        string semilla_i = sequence.substr(i,len_seed);
        string semilla_f = "";
        for(int j = 0; j < semilla_i.size(); j++){
            if(seedPattern[j] == '1') semilla_f += semilla_i[j];
        }
        v_output.push_back({semilla_f, i});
    }
    return v_output;
}

unordered_set<string> commonHash(const vector<string>& sequences, const string& seedPattern){
    unordered_set<string> common_h;
    if(sequences.size() == 0) return common_h;
    for(int i = 0; i < sequences.size(); i++){
        vector<pair<string,int>> seeds = extractSeeds(sequences[i], seedPattern);
        unordered_set<string> temporal_common_h;
        for(int j = 0; j < seeds.size(); j++){
            if(i == 0) common_h.insert(seeds[j].first);
            else if(common_h.find(seeds[j].first) != common_h.end()){
                temporal_common_h.insert(seeds[j].first);
            }
        }
        if(temporal_common_h.size() > 0){
            vector<string> v_delete;
            for(auto seed_to_delete : common_h){
                if(temporal_common_h.find(seed_to_delete) == temporal_common_h.end()){
                    v_delete.push_back(seed_to_delete);
                }
            }
            for(string del : v_delete){
                common_h.erase(del);
            }
        }
        else if( i != 0 ){
            common_h.clear();
            return common_h;
        }
    }
    return common_h;
}

vector<vector<pair<string,int>>> commonSeeds(const vector<string>& sequences, const string& seedPattern){
    vector<vector<pair<string,int>>> M;
    unordered_set<string> H = commonHash(sequences, seedPattern);
    for(string seq : sequences){
        vector<pair<string,int>> S;
        vector<pair<string,int>> seeds = extractSeeds(seq, seedPattern);
        for(pair<string,int> seed : seeds){
            if(H.find(seed.first) != H.end()){
                S.push_back(seed);
            }
        }
        sort(S.begin(), S.end());
        M.push_back(S);
    }
    return M;
}

unordered_map<string, vector<int>> seedFrequencies(
    const vector<vector<pair<string,int>>>& commonSeedsPerSeq)
{
    unordered_map<string, vector<int>> freqSeed;
    for(int i = 0; i < commonSeedsPerSeq.size(); i++){
        for(pair<string,int> seed : commonSeedsPerSeq[i]){
            if(freqSeed.find(seed.first) == freqSeed.end()){
                vector<int> init_map(commonSeedsPerSeq.size(), 0);
                freqSeed[seed.first] = init_map;
            }
            freqSeed[seed.first][i]++;
        }
    }
    return freqSeed;
}

double computeThreshold(const unordered_map<string, vector<int>>& freqs){
    double umbral = 0.0;
    int n_elem = 0;
    if(freqs.size() == 0) return 0;
    for(auto it : freqs){
        vector<int> freqPerSeed = it.second;
        for(auto cant : freqPerSeed){
            umbral += (cant * cant);
            n_elem++;
        }
    }
    umbral = umbral / n_elem;
    return umbral;
}

vector<vector<pair<string,int>>> removeNoise
(
    const vector<vector<pair<string,int>>>& commonSeedsPerSeq,
    const unordered_map<string,vector<int>> & freqs,
    double threshold
)
{
    vector<string> deleteSeeds;
    vector<vector<pair<string,int>>> new_M;
    new_M = commonSeedsPerSeq;
    for(auto freqSeed_i : freqs){
        int mayor = *std::max_element(freqSeed_i.second.begin(), freqSeed_i.second.end());
        if(mayor > threshold) deleteSeeds.push_back(freqSeed_i.first);
    }
    for(auto seed_d : deleteSeeds){
        for(auto& it : new_M){
            it.erase(
                std::remove_if(it.begin(), it.end(), [&](const auto& par) {
                    return par.first == seed_d;
                }),
                it.end()
            );
        }
    }
    return new_M;
}

struct Root {
    vector<pair<int,int>> positionsPerSequence;
};

void backtrack(
    int seqIndex,
    const vector<vector<int>>& positionsPerSequence,
    int seedLength,
    vector<pair<int,int>>& current,
    vector<Root>& result
)
{
    if(seqIndex == positionsPerSequence.size()){
        Root r;
        r.positionsPerSequence = current;
        result.push_back(r);
        return;
    }
    for(int pos : positionsPerSequence[seqIndex]){
        current.push_back({pos, pos + seedLength});
        backtrack(seqIndex + 1, positionsPerSequence, seedLength, current, result);
        current.pop_back();
    }
}

vector<Root> generateRootsForSeed(
    const string& seed,
    const vector<vector<int>>& positionsPerSequence,
    int seedLength
)
{
    vector<Root> result;
    vector<pair<int,int>> current;
    backtrack(0, positionsPerSequence, seedLength, current, result);
    return result;
}

vector<Root> createAllRoots(
    const vector<vector<pair<string,int>>>& filteredSeeds,
    int seedLength
)
{
    vector<Root> result;
    unordered_map<string,vector<vector<int>>> agrupar;
    for(int i = 0; i < filteredSeeds.size(); i++){
        for(auto it_vec : filteredSeeds[i]){
            string s_seed = it_vec.first;
            if(agrupar.find(s_seed) == agrupar.end()){
                vector<vector<int>> v_i(filteredSeeds.size());
                agrupar[s_seed] = v_i;
            }
            agrupar[s_seed][i].push_back(it_vec.second);
        }
    }
    for(auto& m_seed : agrupar){
        vector<Root> rootsDeEstaSemilla = generateRootsForSeed(m_seed.first, m_seed.second, seedLength);
        result.insert(result.end(), rootsDeEstaSemilla.begin(), rootsDeEstaSemilla.end());
    }
    return result;
}

bool haveSameOffset(const Root& root_a, const Root& root_b) {
    int n_seqs = root_a.positionsPerSequence.size();
    if (n_seqs != (int)root_b.positionsPerSequence.size()) return false;
    int offset_0 = root_b.positionsPerSequence[0].first - root_a.positionsPerSequence[0].first;
    for (int k = 1; k < n_seqs; k++) {
        int offset_k = root_b.positionsPerSequence[k].first - root_a.positionsPerSequence[k].first;
        if (offset_k != offset_0) return false;
    }
    return true;
}

bool overlapsInAllSequences(const Root& root_a, const Root& root_b) {
    int n_seqs = root_a.positionsPerSequence.size();
    for (int k = 0; k < n_seqs; k++) {
        int start_a = root_a.positionsPerSequence[k].first;
        int end_a   = root_a.positionsPerSequence[k].second;
        int start_b = root_b.positionsPerSequence[k].first;
        int end_b   = root_b.positionsPerSequence[k].second;
        bool no_overlap = (end_a <= start_b) || (end_b <= start_a);
        if (no_overlap) return false;
    }
    return true;
}

Root mergeTwoRoots(const Root& root_a, const Root& root_b) {
    Root root_merged;
    int n_seqs = root_a.positionsPerSequence.size();
    root_merged.positionsPerSequence.resize(n_seqs);
    for (int k = 0; k < n_seqs; k++) {
        int new_start = min(root_a.positionsPerSequence[k].first,  root_b.positionsPerSequence[k].first);
        int new_end   = max(root_a.positionsPerSequence[k].second, root_b.positionsPerSequence[k].second);
        root_merged.positionsPerSequence[k] = {new_start, new_end};
    }
    return root_merged;
}

vector<Root> mergeOverlappingRoots(const vector<Root>& roots) {
    vector<Root> v_current = roots;
    bool huboFusion = true;
    while (huboFusion) {
        huboFusion = false;
        vector<Root> v_next;
        vector<bool> v_usado(v_current.size(), false);
        for (int i = 0; i < (int)v_current.size(); i++) {
            if (v_usado[i]) continue;
            Root root_fusionada = v_current[i];
            v_usado[i] = true;
            for (int j = i + 1; j < (int)v_current.size(); j++) {
                if (v_usado[j]) continue;
                if (overlapsInAllSequences(root_fusionada, v_current[j]) &&
                    haveSameOffset(root_fusionada, v_current[j])) {
                    root_fusionada = mergeTwoRoots(root_fusionada, v_current[j]);
                    v_usado[j] = true;
                    huboFusion = true;
                }
            }
            v_next.push_back(root_fusionada);
        }
        v_current = v_next;
    }
    return v_current;
}

bool aAntesB(const Root& root_a, const Root& root_b) {
    int n_seqs = root_a.positionsPerSequence.size();
    for (int k = 0; k < n_seqs; k++) {
        if (root_a.positionsPerSequence[k].second > root_b.positionsPerSequence[k].first) {
            return false;
        }
    }
    return true;
}

vector<int> longestCompatibleChain(const vector<Root>& roots) {
    int n_roots = roots.size();
    if (n_roots == 0) return {};
    vector<int> v_topoOrder(n_roots);
    for (int i = 0; i < n_roots; i++) v_topoOrder[i] = i;
    sort(v_topoOrder.begin(), v_topoOrder.end(), [&](int i, int j) {
        return roots[i].positionsPerSequence[0].first < roots[j].positionsPerSequence[0].first;
    });
    vector<Root> v_rootsOrdenadas(n_roots);
    for (int i = 0; i < n_roots; i++) {
        v_rootsOrdenadas[i] = roots[v_topoOrder[i]];
    }
    vector<int> v_dp(n_roots, 1);
    vector<int> v_padre(n_roots, -1);
    vector<vector<int>> v_chainsByLength;
    for (int i = 0; i < n_roots; i++) {
        for (int len = (int)v_chainsByLength.size() - 1; len >= 0; len--) {
            bool encontrado = false;
            for (int ultimo : v_chainsByLength[len]) {
                if (aAntesB(v_rootsOrdenadas[ultimo], v_rootsOrdenadas[i])) {
                    v_dp[i] = len + 1;
                    v_padre[i] = ultimo;
                    encontrado = true;
                    break;
                }
            }
            if (encontrado) break;
        }
        while ((int)v_chainsByLength.size() <= v_dp[i]) {
            v_chainsByLength.push_back({});
        }
        v_chainsByLength[v_dp[i]].push_back(i);
    }
    int mejor_nodo = 0;
    for (int i = 1; i < n_roots; i++) {
        if (v_dp[i] > v_dp[mejor_nodo]) mejor_nodo = i;
    }
    vector<int> v_camino;
    int actual = mejor_nodo;
    while (actual != -1) {
        v_camino.push_back(actual);
        actual = v_padre[actual];
    }
    reverse(v_camino.begin(), v_camino.end());
    vector<int> v_caminoOriginal;
    for (int idx : v_camino) {
        v_caminoOriginal.push_back(v_topoOrder[idx]);
    }
    return v_caminoOriginal;
}

vector<vector<string>> extractGaps(const vector<string>& sequences,
                                    const vector<Root>& chosenChain)
{
    int n_seqs = sequences.size();
    int n_roots = chosenChain.size();
    vector<vector<string>> v_gaps(n_roots + 1, vector<string>(n_seqs));
    for (int k = 0; k < n_seqs; k++) {
        int cursor = 0;
        for (int i = 0; i < n_roots; i++) {
            int start_root = chosenChain[i].positionsPerSequence[k].first;
            int end_root   = chosenChain[i].positionsPerSequence[k].second;
            v_gaps[i][k] = sequences[k].substr(cursor, start_root - cursor);
            cursor = end_root;
        }
        v_gaps[n_roots][k] = sequences[k].substr(cursor, sequences[k].size() - cursor);
    }
    return v_gaps;
}

vector<string> alignWithExternalMSA(const vector<string>& gapGroup)
{
    int n_seqs = gapGroup.size();
    bool todas_vacias = true;
    for (const string& s : gapGroup) {
        if (!s.empty()) { todas_vacias = false; break; }
    }
    if (todas_vacias) return gapGroup;
    string archivo_entrada = "temp_input.fasta";
    string archivo_salida  = "temp_output.fasta";
    ofstream f_out(archivo_entrada);
    for (int k = 0; k < n_seqs; k++) {
        f_out << ">seq" << k << "\n" << gapGroup[k] << "\n";
    }
    f_out.close();
    string comando = "mafft --quiet " + archivo_entrada + " > " + archivo_salida;
    int resultado_llamada = system(comando.c_str());
    if (resultado_llamada != 0) {
        return gapGroup;
    }
    vector<string> v_alineadas;
    ifstream f_in(archivo_salida);
    string linea, secuencia_actual;
    bool primera = true;
    while (getline(f_in, linea)) {
        if (!linea.empty() && linea[0] == '>') {
            if (!primera) v_alineadas.push_back(secuencia_actual);
            secuencia_actual = "";
            primera = false;
        } else {
            secuencia_actual += linea;
        }
    }
    if (!secuencia_actual.empty()) v_alineadas.push_back(secuencia_actual);
    remove(archivo_entrada.c_str());
    remove(archivo_salida.c_str());
    return v_alineadas;
}

vector<string> alignWithExternalMSA_dummy(const vector<string>& gapGroup) {
    size_t max_len = 0;
    for (const string& s : gapGroup) max_len = max(max_len, s.size());
    vector<string> v_resultado = gapGroup;
    for (string& s : v_resultado) {
        s += string(max_len - s.size(), '-');
    }
    return v_resultado;
}

vector<string> assembleFinalAlignment(
    const vector<Root>& chosenChain,
    const vector<vector<string>>& alignedGaps,
    const vector<string>& originalSequences)
{
    int n_seqs = originalSequences.size();
    int n_roots = chosenChain.size();
    vector<string> v_alineamientoFinal(n_seqs, "");
    for (int k = 0; k < n_seqs; k++) {
        for (int i = 0; i < n_roots; i++) {
            v_alineamientoFinal[k] += alignedGaps[i][k];
            int start_root = chosenChain[i].positionsPerSequence[k].first;
            int end_root   = chosenChain[i].positionsPerSequence[k].second;
            v_alineamientoFinal[k] += originalSequences[k].substr(start_root, end_root - start_root);
        }
        v_alineamientoFinal[k] += alignedGaps[n_roots][k];
    }
    return v_alineamientoFinal;
}

double probarPipeline(const vector<string>& secuencias, const string& patron,
                      vector<string>& alineamientoSalida) {
    auto inicio = chrono::high_resolution_clock::now();

    auto M = commonSeeds(secuencias, patron);
    auto freq = seedFrequencies(M);
    double th = computeThreshold(freq);
    auto filtered = removeNoise(M, freq, th);
    auto allRoots = createAllRoots(filtered, patron.size());
    auto mergedRoots = mergeOverlappingRoots(allRoots);
    auto chainIdx = longestCompatibleChain(mergedRoots);

    if (chainIdx.empty()) {
        alineamientoSalida = secuencias;
        auto fin = chrono::high_resolution_clock::now();
        return chrono::duration<double>(fin - inicio).count();
    }

    vector<Root> chosenChain;
    for (int idx : chainIdx) chosenChain.push_back(mergedRoots[idx]);
    auto gaps = extractGaps(secuencias, chosenChain);

    vector<vector<string>> alignedGaps;
    for (auto& gapGroup : gaps)
        alignedGaps.push_back(alignWithExternalMSA_dummy(gapGroup));

    alineamientoSalida = assembleFinalAlignment(chosenChain, alignedGaps, secuencias);

    auto fin = chrono::high_resolution_clock::now();
    return chrono::duration<double>(fin - inicio).count();
}

void ejemploManual() {
    cout << string(40, '=') << endl;
    cout << "   EJEMPLO MANUAL: FAME PASO A PASO" << endl;
    cout << string(40, '=') << endl;

    vector<string> v_seqs = {"CGTACGAAATGCATC", "CGTACGGGGTGCATC", "CGTACGCCCTGCATC"};
    string seedPattern = "111";

    cout << "\nEntrada: " << v_seqs[0] << ", " << v_seqs[1] << ", " << v_seqs[2] << "  (15b)" << endl;
    cout << "Patron: \"" << seedPattern << "\"  |  Bloques conservados [0,6) y [9,15), variable [6,9)" << endl << endl;

    auto M = commonSeeds(v_seqs, seedPattern);
    int n_sem = 0;
    for (auto& s : M) n_sem += (int)s.size();
    cout << "Paso 1 - Semillas comunes: " << n_sem << " (CGT,GTA,TAC,ACG en bloque 1; TGC,GCA,CAT,ATC en bloque 2)" << endl;

    auto freq = seedFrequencies(M);
    double th = computeThreshold(freq);
    auto filtered = removeNoise(M, freq, th);
    int n_fil = 0;
    for (auto& s : filtered) n_fil += (int)s.size();
    cout << "Paso 2 - Filtrado RMS: umbral=" << th << ", " << n_fil << "/" << n_sem << " conservadas (todas aparecen 1 vez)" << endl;

    auto allRoots = createAllRoots(filtered, (int)seedPattern.size());
    auto mergedRoots = mergeOverlappingRoots(allRoots);
    cout << "Paso 3 - Raices: " << allRoots.size() << " creadas -> " << mergedRoots.size() << " fusionadas por solapamiento" << endl;

    auto chainIdx = longestCompatibleChain(mergedRoots);
    cout << "Paso 4 - Cadena compatible: " << chainIdx.size() << " raices (A=[0,6) antes que B=[9,15))" << endl;

    vector<Root> chosenChain;
    for (int idx : chainIdx) chosenChain.push_back(mergedRoots[idx]);
    auto gaps = extractGaps(v_seqs, chosenChain);
    cout << "Paso 5 - Huecos:";
    for (int i = 0; i < (int)gaps.size(); i++) {
        cout << " [";
        for (int k = 0; k < (int)gaps[i].size(); k++)
            cout << (k ? "," : "") << "'" << gaps[i][k] << "'";
        cout << "]";
    }
    cout << endl << endl;

    vector<vector<string>> alignedGaps;
    for (auto& gapGroup : gaps)
        alignedGaps.push_back(alignWithExternalMSA_dummy(gapGroup));
    auto finalAlignment = assembleFinalAlignment(chosenChain, alignedGaps, v_seqs);

    cout << "Alineamiento final:" << endl;
    for (int i = 0; i < (int)finalAlignment.size(); i++)
        cout << "  Seq " << i << ": " << finalAlignment[i] << endl;
    cout << endl;
}

string mutarConIndeles(const string& ref, double tasaSub, double tasaIns, double tasaDel) {
    string bases = "ACGT";
    string res;
    for (int i = 0; i < (int)ref.size(); i++) {
        if ((double)rand() / RAND_MAX < tasaDel) {
            continue;
        }
        if ((double)rand() / RAND_MAX < tasaIns) {
            res += bases[rand() % 4];
        }
        if ((double)rand() / RAND_MAX < tasaSub) {
            char b;
            do { b = bases[rand() % 4]; } while (b == ref[i]);
            res += b;
        } else {
            res += ref[i];
        }
    }
    return res;
}

void pruebaCorta() {
    cout << string(40, '=') << endl;
    cout << "   PRUEBA CORTA: 16S rRNA (50 bases)" << endl;
    cout << string(40, '=') << endl;

    vector<string> v_seqs = {
        "AAATTGAAGAGTTTGATCATGGCTCAGATTGAACGCTGGCGGCAGGCCTA",
        "TTATCGGAGAGTTTGATCCTGGCTCAGGACGAACGCTGGCGGCGTGCCTA",
        "TTTATGGAGAGTTTGATCCTGGCTCAGGATGAACGCTGGCGGCGTGCCTA"
    };

    cout << "\nEntrada: E. coli, B. subtilis, S. aureus  (50b cada una)" << endl;

    string patron = "111111";
    vector<string> alineamiento;
    double tiempo = probarPipeline(v_seqs, patron, alineamiento);

    cout << "Tiempo: " << tiempo << "s" << endl;
    cout << "Alineamiento:" << endl;
    for (int i = 0; i < (int)alineamiento.size(); i++) {
        int g = (int)count(alineamiento[i].begin(), alineamiento[i].end(), '-');
        cout << "  Seq " << i << ": " << alineamiento[i] << "  (" << g << " gaps)" << endl;
    }
    cout << endl;
}

void pruebaLarga() {
    cout << string(40, '=') << endl;
    cout << "   PRUEBA LARGA: 16S rRNA (~1500 bases)" << endl;
    cout << string(40, '=') << endl;

    vector<string> v_seqs = {
        "AAATTGAAGAGTTTGATCATGGCTCAGATTGAACGCTGGCGGCAGGCCTAACACATGCAAGTCGAACGGTAACAGGAAGAAGCTTGCTCTTTGCTGACGAGTGGCGGACGGGTGAGTAATGTCTGGGAAACTGCCTGATGGAGGGGGATAACTACTGGAAACGGTAGCTAATACCGCATAACGTCGCAAGACCAAAGAGGGGGACCTTCGGGCCTCTTGCCATCGGATGTGCCCAGATGGGATTAGCTAGTAGGTGGGGTAACGGCTCACCTAGGCGACGATCCCTAGCTGGTCTGAGAGGATGACCAGCCACACTGGAACTGAGACACGGTCCAGACTCCTACGGGAGGCAGCAGTGGGGAATATTGCACAATGGGCGCAAGCCTGATGCAGCCATGCCGCGTGTATGAAGAAGGCCTTCGGGTTGTAAAGTACTTTCAGCGGGGAGGAAGGGAGTAAAGTTAATACCTTTGCTCATTGACGTTACCCGCAGAAGAAGCACCGGCTAACTCCGTGCCAGCAGCCGCGGTAATACGGAGGGTGCAAGCGTTAATCGGAATTACTGGGCGTAAAGCGCACGCAGGCGGTTTGTTAAGTCAGATGTGAAATCCCCGGGCTCAACCTGGGAACTGCATCTGATACTGGCAAGCTTGAGTCTCGTAGAGGGGGGTAGAATTCCAGGTGTAGCGGTGAAATGCGTAGAGATCTGGAGGAATACCGGTGGCGAAGGCGGCCCCCTGGACGAAGACTGACGCTCAGGTGCGAAAGCGTGGGGAGCAAACAGGATTAGATACCCTGGTAGTCCACGCCGTAAACGATGTCGACTTGGAGGTTGTGCCCTTGAGGCGTGGCTTCCGGAGCTAACGCGTTAAGTCGACCGCCTGGGGAGTACGGCCGCAAGGTTAAAACTCAAATGAATTGACGGGGGCCCGCACAAGCGGTGGAGCATGTGGTTTAATTCGATGCAACGCGAAGAACCTTACCTGGTCTTGACATCCACGGAAGTTTTCAGAGATGAGAATGTGCCTTCGGGAACCGTGAGACAGGTGCTGCATGGCTGTCGTCAGCTCGTGTTGTGAAATGTTGGGTTAAGTCCCGCAACGAGCGCAACCCTTATCCTTTGTTGCCAGCGGTCCGGCCGGGAACTCAAAGGAGACTGCCAGTGATAAACTGGAGGAAGGTGGGGATGACGTCAAGTCATCATGGCCCTTACGACCAGGGCTACACACGTGCTACAATGGCGCATACAAAGAGAAGCGACCTCGCGAGAGCAAGCGGACCTCATAAAGTGCGTCGTAGTCCGGATTGGAGTCTGCAACTCGACTCCATGAAGTCGGAATCGCTAGTAATCGTGGATCAGAATGCCACGGTGAATACGTTCCCGGGCCTTGTACACACCGCCCGTCACACCATGGGAGTGGGTTGCAAAAGAAGTAGGTAGCTTAACCTTCGGGAGGGCGCTTACCACTTTGTGATTCATGACTGGGGTGAAGTCGTAACAAGGTAACCGTAGGGGAACCTGCGGTTGGATCACCTCCTTA",
        "TTATCGGAGAGTTTGATCCTGGCTCAGGACGAACGCTGGCGGCGTGCCTAATACATGCAAGTCGAGCGGACAGATGGGAGCTTGCTCCCTGATGTTAGCGGCGGACGGGTGAGTAACACGTGGGTAACCTGCCTGTAAGACTGGGATAACTCCGGGAAACCGGGGCTAATACCGGATGGTTGTTTGAACCGCATGGTTCAAACATAAAAGGTGGCTTCGGCTACCACTTACAGATGGACCCGCGGCGCATTAGCTAGTTGGTGAGGTAACGGCTCACCAAGGCGACGATGCGTAGCCGACCTGAGAGGGTGATCGGCCACACTGGGACTGAGACACGGCCCAGACTCCTACGGGAGGCAGCAGTAGGGAATCTTCCGCAATGGACGAAAGTCTGACGGAGCAACGCCGCGTGAGTGATGAAGGTTTTCGGATCGTAAAGCTCTGTTGTTAGGGAAGAACAAGTGCCGTTCGAATAGGGCGGTACCTTGACGGTACCTAACCAGAAAGCCACGGCTAACTACGTGCCAGCAGCCGCGGTAATACGTAGGTGGCAAGCGTTGTCCGGAATTATTGGGCGTAAAGGGCTCGCAGGCGGTTTCTTAAGTCTGATGTGAAAGCCCCCGGCTCAACCGGGGAGGGTCATTGGAAACTGGGGAACTTGAGTGCAGAAGAGGAGAGTGGAATTCCACGTGTAGCGGTGAAATGCGTAGAGATGTGGAGGAACACCAGTGGCGAAGGCGACTCTCTGGTCTGTAACTGACGCTGAGGAGCGAAAGCGTGGGGAGCGAACAGGATTAGATACCCTGGTAGTCCACGCCGTAAACGATGAGTGCTAAGTGTTAGGGGGTTTCCGCCCCTTAGTGCTGCAGCTAACGCATTAAGCACTCCGCCTGGGGAGTACGGTCGCAAGACTGAAACTCAAAGGAATTGACGGGGGCCCGCACAAGCGGTGGAGCATGTGGTTTAATTCGAAGCAACGCGAAGAACCTTACCAGGTCTTGACATCCTCTGACAATCCTAGAGATAGGACGTCCCCTTCGGGGGCAGAGTGACAGGTGGTGCATGGTTGTCGTCAGCTCGTGTCGTGAGATGTTGGGTTAAGTCCCGCAACGAGCGCAACCCTTGATCTTAGTTGCCAGCATTCAGTTGGGCACTCTAAGGTGACTGCCGGTGACAAACCGGAGGAAGGTGGGGATGACGTCAAATCATCATGCCCCTTATGACCTGGGCTACACACGTGCTACAATGGACAGAACAAAGGGCAGCGAAACCGCGAGGTTAAGCCAATCCCACAAATCTGTTCTCAGTTCGGATCGCAGTCTGCAACTCGACTGCGTGAAGCTGGAATCGCTAGTAATCGCGGATCAGCATGCCGCGGTGAATACGTTCCCGGGCCTTGTACACACCGCCCGTCACACCACGAGAGTTTGTAACACCCGAAGTCGGTGAGGTAACCTTTTAGGAGCCAGCCGCCGAAGGTGGGACAGATGATTGGGGTGAAGTCGTAACAAGGTAGCCGTATCGGAAGGTGCGGCTGGATCACCTCCTTT",
        "TTTATGGAGAGTTTGATCCTGGCTCAGGATGAACGCTGGCGGCGTGCCTAATACATGCAAGTCGAGCGAACGGACGAGAAGCTTGCTTCTCTGATGTTAGCGGCGGACGGGTGAGTAACACGTGGATAACCTACCTATAAGACTGGGATAACTTCGGGAAACCGGAGCTAATACCGGATAATATTTTGAACCGCATGGTTCAAAAGTGAAAGACGGTCTTGCTGTCACTTATAGATGGATCCGCGCTGCATTAGCTAGTTGGTAAGGTAACGGCTTACCAAGGCAACGATACGTAGCCGACCTGAGAGGGTGATCGGCCACACTGGAACTGAGACACGGTCCAGACTCCTACGGGAGGCAGCAGTAGGGAATCTTCCGCAATGGGCGAAAGCCTGACGGAGCAACGCCGCGTGAGTGATGAAGGTCTTCGGATCGTAAAACTCTGTTATTAGGGAAGAACATATGTGTAAGTAACTGTGCACATCTTGACGGTACCTAATCAGAAAGCCACGGCTAACTACGTGCCAGCAGCCGCGGTAATACGTAGGTGGCAAGCGTTATCCGGAATTATTGGGCGTAAAGCGCGCGTAGGCGGTTTTTTAAGTCTGATGTGAAAGCCCACGGCTCAACCGTGGAGGGTCATTGGAAACTGGAAAACTTGAGTGCAGAAGAGGAAAGTGGAATTCCATGTGTAGCGGTGAAATGCGCAGAGATATGGAGGAACACCAGTGGCGAAGGCGACTTTCTGGTCTGTAACTGACGCTGATGTGCGAAAGCGTGGGGATCAAACAGGATTAGATACCCTGGTAGTCCACGCCGTAAACGATGAGTGCTAAGTGTTAGGGGGTTTCCGCCCCTTAGTGCTGCAGCTAACGCATTAAGCACTCCGCCTGGGGAGTACGACCGCAAGGTTGAAACTCAAAGGAATTGACGGGGACCCGCACAAGCGGTGGAGCATGTGGTTTAATTCGAAGCAACGCGAAGAACCTTACCAAATCTTGACATCCTTTGACAACTCTAGAGATAGAGCCTTCCCCTTCGGGGGACAAAGTGACAGGTGGTGCATGGTTGTCGTCAGCTCGTGTCGTGAGATGTTGGGTTAAGTCCCGCAACGAGCGCAACCCTTAAGCTTAGTTGCCATCATTAAGTTGGGCACTCTAAGTTGACTGCCGGTGACAAACCGGAGGAAGGTGGGGATGACGTCAAATCATCATGCCCCTTATGATTTGGGCTACACACGTGCTACAATGGACAATACAAAGGGCAGCGAAACCGCGAGGTCAAGCAAATCCCATAAAGTTGTTCTCAGTTCGGATTGTAGTCTGCAACTCGACTACATGAAGCTGGAATCGCTAGTAATCGTAGATCAGCATGCTACGGTGAATACGTTCCCGGGTATTGTACACACCGCCCGTCACACCACGAGAGTTTGTAACACCCGAAGCCGGTGGAGTAACCTTTTAGGAGCTAGCCGTCGAAGGTGGGACAAATGATTGGGGTGAAGTCGTAACAAGGTAGCCGTATCGGAAGGTGCGGCTGGATCACCTCCTTT"
    };

    int n0 = (int)v_seqs[0].size(), n1 = (int)v_seqs[1].size(), n2 = (int)v_seqs[2].size();
    cout << "\nEntrada: E. coli (" << n0 << "b), B. subtilis (" << n1 << "b), S. aureus (" << n2 << "b)" << endl;
    cout << "        16S rRNA con indels naturales en regiones V1-V9" << endl;

    string patron = "1111111";

    auto inicio = chrono::high_resolution_clock::now();
    auto M = commonSeeds(v_seqs, patron);
    auto freq = seedFrequencies(M);
    double th = computeThreshold(freq);
    auto filtered = removeNoise(M, freq, th);
    auto allRoots = createAllRoots(filtered, (int)patron.size());
    auto mergedRoots = mergeOverlappingRoots(allRoots);
    auto chainIdx = longestCompatibleChain(mergedRoots);
    auto fin = chrono::high_resolution_clock::now();
    double t = chrono::duration<double>(fin - inicio).count();

    int s1 = 0, s2 = 0;
    for (auto& s : M) s1 += (int)s.size();
    for (auto& s : filtered) s2 += (int)s.size();

    cout << "\nSemillas: " << s1 << " comunes -> " << s2 << " tras filtro (umbral " << th << ")" << endl;

    if (!chainIdx.empty()) {
        vector<Root> chosenChain;
        for (int idx : chainIdx) chosenChain.push_back(mergedRoots[idx]);
        auto gaps = extractGaps(v_seqs, chosenChain);
        size_t maxGap = 0;
        for (auto& g : gaps)
            for (auto& s : g) maxGap = max(maxGap, s.size());

        vector<vector<string>> alignedGaps;
        for (auto& gapGroup : gaps)
            alignedGaps.push_back(alignWithExternalMSA_dummy(gapGroup));
        auto fa = assembleFinalAlignment(chosenChain, alignedGaps, v_seqs);

        cout << "Raices: " << allRoots.size() << " -> " << mergedRoots.size() << " fusionadas" << endl;
        cout << "Cadena: " << chainIdx.size() << " bloques, rango ["
             << chosenChain.front().positionsPerSequence[0].first << ", "
             << chosenChain.back().positionsPerSequence[0].second << ")" << endl;
        cout << "Huecos: " << gaps.size() << " grupos, max " << maxGap << " bases" << endl;
        cout << "Gaps por secuencia:";
        for (int k = 0; k < (int)fa.size(); k++)
            cout << " Seq" << k << "=" << (int)count(fa[k].begin(), fa[k].end(), '-');
        cout << endl;
        cout << "Tiempo: " << t << "s" << endl;

        cout << "\nAlineamiento completo:" << endl;
        for (int k = 0; k < (int)fa.size(); k++)
            cout << "  Seq " << k << ": " << fa[k] << endl;
    }
    cout << endl;
}

int main() {
    ejemploManual();
    pruebaCorta();
    pruebaLarga();
    return 0;
}
