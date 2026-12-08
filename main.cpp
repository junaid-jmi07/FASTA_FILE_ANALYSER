#include <algorithm>
#include <cctype>
#include <cmath>
#include <ctime>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

using namespace std;

// ============================================================================
// DATA STRUCTURES
// ============================================================================

struct DNASequence {
    string header = "Untitled_Sequence";
    string accession = "Untitled";
    string description = "";
    string sequence = "";
    int ambiguousCount = 0;
    bool rnaConverted = false;

    int getLength() const { return static_cast<int>(sequence.length()); }
    bool isValid() const {
        if (sequence.empty()) return false;
        for (char c : sequence) {
            if (c == 'A' || c == 'T' || c == 'G' || c == 'C') return true;
        }
        return false;
    }
};

struct WindowPoint {
    int start = 0;
    int end = 0;
    double gcPercent = 0.0;
};

struct CompositionStats {
    int length = 0;
    int completeCodons = 0;
    int countA = 0, countT = 0, countG = 0, countC = 0, countAmbiguous = 0;
    double pctA = 0.0, pctT = 0.0, pctG = 0.0, pctC = 0.0, pctAmbiguous = 0.0;
    double gcPercent = 0.0;
    double atPercent = 0.0;
    double atGcRatio = 0.0;
    double gcSkew = 0.0;
    double atSkew = 0.0;
    double tmValue = 0.0;
    string tmMethod = "";
    vector<WindowPoint> gcProfile;
};

enum class GeneticCodeTable {
    Standard = 1,
    VertebrateMitochondrial = 2,
    BacterialArchaeal = 11
};

struct CodonUsageEntry {
    string codon;
    char aminoAcid = '?';
    int count = 0;
    double frequencyPer1000 = 0.0;
    double rscu = 0.0;
};

struct FrameTranslation {
    int frame = 1; // +1, +2, +3, -1, -2, -3
    string protein;
};

struct CodonHit {
    string codon;
    int position = 0; // 1-based
    int frame = 1;    // +1, +2, +3
    bool isStart = true;
};

struct ORFRecord {
    int frame = 1;      // +1, +2, +3, -1, -2, -3
    int startPos = 0;   // 1-based on forward strand
    int endPos = 0;     // 1-based on forward strand
    int lengthBP = 0;
    int lengthAA = 0;
    string protein;
};

struct RestrictionEnzyme {
    string name;
    string site;
    int cutOffset;      // offset from 5' end of recognition site
    string overhang;    // "5' sticky", "3' sticky", or "Blunt"
};

struct RestrictionHit {
    string enzymeName;
    string site;
    string overhang;
    vector<int> cutPositions; // 1-based positions after which cut occurs
    vector<int> fragmentSizes;
};

struct MotifHit {
    string motifName;
    string pattern;
    char strand = '+';
    int position = 0; // 1-based on forward strand
    string matchedSeq;
};

struct CpGIsland {
    int startPos = 0; // 1-based
    int endPos = 0;   // 1-based
    int length = 0;
    double gcPercent = 0.0;
    double obsExpRatio = 0.0;
};

struct ProteinStats {
    string sourceLabel;
    string sequence;
    int length = 0;
    double molecularWeightDa = 0.0;
    double molecularWeightKDa = 0.0;
    double netChargeAt74 = 0.0;
    double isoelectricPoint = 0.0;
    double gravyScore = 0.0;
    int nonPolarCount = 0;
    int polarCount = 0;
    int positiveCount = 0;
    int negativeCount = 0;
    map<char, int> aaCounts;
};

struct AnalysisReport {
    DNASequence dna;
    GeneticCodeTable geneticCode = GeneticCodeTable::Standard;
    CompositionStats composition;
    string complementStrand;
    string reverseComplementStrand;
    string mrnaStrand;
    vector<FrameTranslation> sixFrames;
    vector<CodonUsageEntry> codonUsage;
    vector<CodonHit> startStopHits;
    vector<ORFRecord> orfs;
    bool hasLongestORF = false;
    ORFRecord longestORF;
    vector<RestrictionHit> restrictionHits;
    vector<MotifHit> presetMotifHits;
    vector<CpGIsland> cpgIslands;
    ProteinStats proteinStats;
};

// ============================================================================
// UTILITY HELPERS
// ============================================================================

static string trimString(const string &s) {
    size_t start = s.find_first_not_of(" \t\r\n");
    if (start == string::npos) return "";
    size_t end = s.find_last_not_of(" \t\r\n");
    return s.substr(start, end - start + 1);
}

static bool isIUPACNucleotide(char ch) {
    switch (ch) {
        case 'A': case 'T': case 'G': case 'C':
        case 'N': case 'R': case 'Y': case 'S':
        case 'W': case 'K': case 'M': case 'B':
        case 'D': case 'H': case 'V':
            return true;
        default:
            return false;
    }
}

static string geneticCodeName(GeneticCodeTable table) {
    switch (table) {
        case GeneticCodeTable::Standard:
            return "Standard (NCBI Table 1)";
        case GeneticCodeTable::VertebrateMitochondrial:
            return "Vertebrate Mitochondrial (NCBI Table 2)";
        case GeneticCodeTable::BacterialArchaeal:
            return "Bacterial & Archaeal (NCBI Table 11)";
    }
    return "Standard (NCBI Table 1)";
}

static string currentTimestamp() {
    time_t now = time(nullptr);
    tm localTm{};
#if defined(_WIN32)
    localtime_s(&localTm, &now);
#else
    localtime_r(&now, &localTm);
#endif
    char buf[64];
    strftime(buf, sizeof(buf), "%Y-%m-%d %H:%M:%S", &localTm);
    return string(buf);
}

static string formatDouble(double val, int precision = 2) {
    ostringstream oss;
    oss << fixed << setprecision(precision) << val;
    return oss.str();
}

static string frameLabel(int frame) {
    return (frame > 0 ? "+" : "") + to_string(frame);
}

// ============================================================================
// CLASS 1: FastaParser
// ============================================================================

class FastaParser {
public:
    static vector<DNASequence> parseStream(istream &in, bool stopOnEmptyLine) {
        vector<DNASequence> records;
        DNASequence current;
        bool hasData = false;
        string line;

        while (getline(in, line)) {
            if (!line.empty() && line.back() == '\r') {
                line.pop_back();
            }

            if (stopOnEmptyLine && trimString(line).empty()) {
                break;
            }
            if (trimString(line).empty()) {
                continue;
            }

            if (line[0] == '>') {
                if (hasData && !current.sequence.empty()) {
                    records.push_back(current);
                }
                current = DNASequence();
                parseHeader(line.substr(1), current);
                hasData = true;
                continue;
            }

            hasData = true;
            for (char raw : line) {
                char ch = static_cast<char>(toupper(static_cast<unsigned char>(raw)));
                if (ch == 'U') {
                    ch = 'T';
                    current.rnaConverted = true;
                }
                if (isIUPACNucleotide(ch)) {
                    current.sequence += ch;
                    if (ch != 'A' && ch != 'T' && ch != 'G' && ch != 'C') {
                        current.ambiguousCount++;
                    }
                }
            }
        }

        if (hasData && !current.sequence.empty()) {
            records.push_back(current);
        }
        return records;
    }

    static vector<DNASequence> loadFromFile(const string &path) {
        ifstream file(path);
        if (!file.is_open()) {
            return {};
        }
        return parseStream(file, false);
    }

    static vector<DNASequence> loadFromStdin() {
        cout << "\nPaste FASTA sequence(s) from NCBI (or raw DNA/RNA).\n";
        cout << "After pasting, press ENTER on an empty line.\n\n";
        return parseStream(cin, true);
    }

private:
    static void parseHeader(const string &rawHeader, DNASequence &seq) {
        string clean = trimString(rawHeader);
        if (clean.empty()) {
            seq.header = "Untitled_Sequence";
            seq.accession = "Untitled";
            seq.description = "";
            return;
        }
        seq.header = clean;
        size_t spacePos = clean.find_first_of(" \t");
        if (spacePos == string::npos) {
            seq.accession = clean;
            seq.description = "";
        } else {
            seq.accession = clean.substr(0, spacePos);
            seq.description = trimString(clean.substr(spacePos + 1));
        }
    }
};

// ============================================================================
// CLASS 2: CompositionAnalyzer
// ============================================================================

class CompositionAnalyzer {
public:
    static void countNucleotides(const string &seq, int &a, int &t, int &g, int &c, int &ambig) {
        a = t = g = c = ambig = 0;
        for (char ch : seq) {
            if (ch == 'A') a++;
            else if (ch == 'T') t++;
            else if (ch == 'G') g++;
            else if (ch == 'C') c++;
            else ambig++;
        }
    }

    static vector<WindowPoint> slidingWindowGC(const string &seq, int window, int step) {
        vector<WindowPoint> profile;
        int len = static_cast<int>(seq.length());
        if (len == 0) return profile;

        if (window <= 0) window = 50;
        if (step <= 0) step = 25;
        if (window > len) window = len;

        for (int start = 0; start < len; start += step) {
            int end = min(start + window, len);
            int gc = 0, valid = 0;
            for (int i = start; i < end; i++) {
                char ch = seq[i];
                if (ch == 'G' || ch == 'C') { gc++; valid++; }
                else if (ch == 'A' || ch == 'T') { valid++; }
            }
            WindowPoint wp;
            wp.start = start + 1;
            wp.end = end;
            wp.gcPercent = (valid > 0) ? (100.0 * gc / valid) : 0.0;
            profile.push_back(wp);
            if (end == len) break;
        }
        return profile;
    }

    static CompositionStats analyze(const DNASequence &dna, int window = 50, int step = 25) {
        CompositionStats st;
        st.length = dna.getLength();
        st.completeCodons = st.length / 3;

        countNucleotides(dna.sequence, st.countA, st.countT, st.countG, st.countC, st.countAmbiguous);

        if (st.length > 0) {
            st.pctA = (st.countA * 100.0) / st.length;
            st.pctT = (st.countT * 100.0) / st.length;
            st.pctG = (st.countG * 100.0) / st.length;
            st.pctC = (st.countC * 100.0) / st.length;
            st.pctAmbiguous = (st.countAmbiguous * 100.0) / st.length;
        }

        int canonical = st.countA + st.countT + st.countG + st.countC;
        int gc = st.countG + st.countC;
        int at = st.countA + st.countT;

        if (canonical > 0) {
            st.gcPercent = (gc * 100.0) / canonical;
            st.atPercent = (at * 100.0) / canonical;
        }
        st.atGcRatio = (gc > 0) ? (static_cast<double>(at) / gc) : 0.0;
        st.gcSkew = (gc > 0) ? (static_cast<double>(st.countG - st.countC) / gc) : 0.0;
        st.atSkew = (at > 0) ? (static_cast<double>(st.countA - st.countT) / at) : 0.0;

        // Melting temperature (Tm)
        if (canonical > 0 && canonical < 14) {
            st.tmValue = 2.0 * at + 4.0 * gc;
            st.tmMethod = "Wallace rule (<14 bp)";
        } else if (canonical >= 14) {
            st.tmValue = 64.9 + 41.0 * (gc - 16.4) / canonical;
            st.tmMethod = "Basic salt-adjusted (>=14 bp, 50 mM Na+)";
        } else {
            st.tmValue = 0.0;
            st.tmMethod = "N/A";
        }

        int autoWin = window;
        int autoStep = step;
        if (st.length > 5000 && window == 50) {
            autoWin = max(100, st.length / 40);
            autoStep = max(50, autoWin / 2);
        }
        st.gcProfile = slidingWindowGC(dna.sequence, autoWin, autoStep);
        return st;
    }
};

// ============================================================================
// CLASS 3: StrandOperator
// ============================================================================

class StrandOperator {
public:
    static char complementBase(char ch) {
        switch (ch) {
            case 'A': return 'T';
            case 'T': return 'A';
            case 'G': return 'C';
            case 'C': return 'G';
            case 'R': return 'Y';
            case 'Y': return 'R';
            case 'S': return 'S';
            case 'W': return 'W';
            case 'K': return 'M';
            case 'M': return 'K';
            case 'B': return 'V';
            case 'V': return 'B';
            case 'D': return 'H';
            case 'H': return 'D';
            default:  return 'N';
        }
    }

    static string complement(const string &seq) {
        string out;
        out.reserve(seq.length());
        for (char ch : seq) {
            out += complementBase(ch);
        }
        return out;
    }

    static string reverseComplement(const string &seq) {
        string comp = complement(seq);
        reverse(comp.begin(), comp.end());
        return comp;
    }

    static string transcribeToMRNA(const string &seq) {
        string mrna = seq;
        for (char &ch : mrna) {
            if (ch == 'T') ch = 'U';
        }
        return mrna;
    }

    static string slice(const string &seq, int start1Based, int end1Based) {
        int len = static_cast<int>(seq.length());
        if (start1Based < 1 || end1Based > len || start1Based > end1Based) {
            return "";
        }
        return seq.substr(start1Based - 1, end1Based - start1Based + 1);
    }
};

// ============================================================================
// CLASS 4: TranslationEngine
// ============================================================================

class TranslationEngine {
private:
    GeneticCodeTable currentTable = GeneticCodeTable::Standard;
    unordered_map<string, char> codonMap;

    void buildTable() {
        codonMap = {
            {"TTT", 'F'}, {"TTC", 'F'}, {"TTA", 'L'}, {"TTG", 'L'},
            {"CTT", 'L'}, {"CTC", 'L'}, {"CTA", 'L'}, {"CTG", 'L'},
            {"ATT", 'I'}, {"ATC", 'I'}, {"ATA", 'I'}, {"ATG", 'M'},
            {"GTT", 'V'}, {"GTC", 'V'}, {"GTA", 'V'}, {"GTG", 'V'},
            {"TCT", 'S'}, {"TCC", 'S'}, {"TCA", 'S'}, {"TCG", 'S'},
            {"CCT", 'P'}, {"CCC", 'P'}, {"CCA", 'P'}, {"CCG", 'P'},
            {"ACT", 'T'}, {"ACC", 'T'}, {"ACA", 'T'}, {"ACG", 'T'},
            {"GCT", 'A'}, {"GCC", 'A'}, {"GCA", 'A'}, {"GCG", 'A'},
            {"TAT", 'Y'}, {"TAC", 'Y'}, {"TAA", '*'}, {"TAG", '*'},
            {"CAT", 'H'}, {"CAC", 'H'}, {"CAA", 'Q'}, {"CAG", 'Q'},
            {"AAT", 'N'}, {"AAC", 'N'}, {"AAA", 'K'}, {"AAG", 'K'},
            {"GAT", 'D'}, {"GAC", 'D'}, {"GAA", 'E'}, {"GAG", 'E'},
            {"TGT", 'C'}, {"TGC", 'C'}, {"TGA", '*'}, {"TGG", 'W'},
            {"CGT", 'R'}, {"CGC", 'R'}, {"CGA", 'R'}, {"CGG", 'R'},
            {"AGT", 'S'}, {"AGC", 'S'}, {"AGA", 'R'}, {"AGG", 'R'},
            {"GGT", 'G'}, {"GGC", 'G'}, {"GGA", 'G'}, {"GGG", 'G'}
        };

        if (currentTable == GeneticCodeTable::VertebrateMitochondrial) {
            codonMap["TGA"] = 'W';
            codonMap["ATA"] = 'M';
            codonMap["AGA"] = '*';
            codonMap["AGG"] = '*';
        }
    }

public:
    explicit TranslationEngine(GeneticCodeTable table = GeneticCodeTable::Standard)
        : currentTable(table) {
        buildTable();
    }

    void setGeneticCode(GeneticCodeTable table) {
        currentTable = table;
        buildTable();
    }

    GeneticCodeTable getGeneticCode() const { return currentTable; }

    char codonToAminoAcid(const string &codon) const {
        auto it = codonMap.find(codon);
        if (it != codonMap.end()) return it->second;
        return 'X'; // Ambiguous / non-canonical codon
    }

    bool isStartCodon(const string &codon) const {
        if (codon == "ATG") return true;
        if (currentTable == GeneticCodeTable::VertebrateMitochondrial) {
            return (codon == "ATA" || codon == "ATT" || codon == "ATC" || codon == "GTG");
        }
        if (currentTable == GeneticCodeTable::BacterialArchaeal) {
            return (codon == "GTG" || codon == "TTG");
        }
        return false;
    }

    bool isStopCodon(const string &codon) const {
        return codonToAminoAcid(codon) == '*';
    }

    vector<string> extractCodons(const string &seq, int frame = 1) const {
        vector<string> codons;
        int offset = (frame >= 1 && frame <= 3) ? (frame - 1) : 0;
        int len = static_cast<int>(seq.length());
        for (int i = offset; i + 2 < len; i += 3) {
            codons.push_back(seq.substr(i, 3));
        }
        return codons;
    }

    string translateFrame(const string &seq, int frame) const {
        string source = (frame > 0) ? seq : StrandOperator::reverseComplement(seq);
        int offset = abs(frame) - 1;
        int len = static_cast<int>(source.length());
        string protein;
        protein.reserve(len / 3);

        for (int i = offset; i + 2 < len; i += 3) {
            protein += codonToAminoAcid(source.substr(i, 3));
        }
        return protein;
    }

    vector<FrameTranslation> translateAllSixFrames(const string &seq) const {
        vector<int> frames = {1, 2, 3, -1, -2, -3};
        vector<FrameTranslation> results;
        for (int f : frames) {
            results.push_back({f, translateFrame(seq, f)});
        }
        return results;
    }

    vector<CodonUsageEntry> analyzeCodonUsage(const string &seq) const {
        static const vector<string> bases = {"T", "C", "A", "G"};
        map<string, int> counts;
        vector<string> orderedCodons;
        for (const string &b1 : bases) {
            for (const string &b2 : bases) {
                for (const string &b3 : bases) {
                    string c = b1 + b2 + b3;
                    orderedCodons.push_back(c);
                    counts[c] = 0;
                }
            }
        }

        int totalCanonicalCodons = 0;
        int len = static_cast<int>(seq.length());
        for (int i = 0; i + 2 < len; i += 3) {
            string c = seq.substr(i, 3);
            if (counts.count(c)) {
                counts[c]++;
                totalCanonicalCodons++;
            }
        }

        map<char, int> aaTotalCount;
        map<char, int> aaSynonymousCodons;
        for (const string &c : orderedCodons) {
            char aa = codonToAminoAcid(c);
            aaTotalCount[aa] += counts[c];
            aaSynonymousCodons[aa]++;
        }

        vector<CodonUsageEntry> table;
        for (const string &c : orderedCodons) {
            char aa = codonToAminoAcid(c);
            CodonUsageEntry entry;
            entry.codon = c;
            entry.aminoAcid = aa;
            entry.count = counts[c];
            entry.frequencyPer1000 = (totalCanonicalCodons > 0)
                ? (1000.0 * entry.count / totalCanonicalCodons) : 0.0;
            if (aaTotalCount[aa] > 0) {
                double expected = static_cast<double>(aaTotalCount[aa]) / aaSynonymousCodons[aa];
                entry.rscu = entry.count / expected;
            } else {
                entry.rscu = 0.0;
            }
            table.push_back(entry);
        }
        return table;
    }
};

// ============================================================================
// CLASS 5: ORFDetector
// ============================================================================

class ORFDetector {
public:
    static vector<CodonHit> findStartStopCodons(const string &seq, const TranslationEngine &engine) {
        vector<CodonHit> hits;
        int len = static_cast<int>(seq.length());
        for (int i = 0; i + 2 < len; i++) {
            string codon = seq.substr(i, 3);
            int frame = (i % 3) + 1;
            if (codon == "ATG") {
                hits.push_back({codon, i + 1, frame, true});
            } else if (engine.isStopCodon(codon)) {
                hits.push_back({codon, i + 1, frame, false});
            }
        }
        return hits;
    }

    static vector<ORFRecord> findAllORFs(const string &seq, const TranslationEngine &engine, int minAA = 10) {
        vector<ORFRecord> orfs;
        int len = static_cast<int>(seq.length());
        string revComp = StrandOperator::reverseComplement(seq);
        vector<int> frames = {1, 2, 3, -1, -2, -3};

        for (int frame : frames) {
            const string &src = (frame > 0) ? seq : revComp;
            int offset = abs(frame) - 1;
            int inORFStart = -1;
            string currentProt;

            for (int i = offset; i + 2 < len; i += 3) {
                string codon = src.substr(i, 3);
                char aa = engine.codonToAminoAcid(codon);

                if (inORFStart == -1) {
                    if (engine.isStartCodon(codon)) {
                        inORFStart = i;
                        currentProt = "M"; // Initiation codon translates as Met
                    }
                } else {
                    if (aa == '*') {
                        int aaLen = static_cast<int>(currentProt.length());
                        if (aaLen >= minAA) {
                            int endIdx = i + 2; // 0-based inclusive end of stop codon
                            ORFRecord rec;
                            rec.frame = frame;
                            rec.lengthBP = endIdx - inORFStart + 1;
                            rec.lengthAA = aaLen;
                            rec.protein = currentProt;
                            if (frame > 0) {
                                rec.startPos = inORFStart + 1;
                                rec.endPos = endIdx + 1;
                            } else {
                                rec.startPos = len - inORFStart;
                                rec.endPos = len - endIdx;
                            }
                            orfs.push_back(rec);
                        }
                        inORFStart = -1;
                        currentProt.clear();
                    } else {
                        currentProt += aa;
                    }
                }
            }
        }

        sort(orfs.begin(), orfs.end(), [](const ORFRecord &a, const ORFRecord &b) {
            if (a.lengthAA != b.lengthAA) return a.lengthAA > b.lengthAA;
            return a.startPos < b.startPos;
        });

        return orfs;
    }
};

// ============================================================================
// CLASS 6: MolecularScanner
// ============================================================================

class MolecularScanner {
public:
    static bool iupacMatches(char patternChar, char seqChar) {
        if (patternChar == seqChar) return true;
        switch (patternChar) {
            case 'N': return true;
            case 'R': return (seqChar == 'A' || seqChar == 'G');
            case 'Y': return (seqChar == 'C' || seqChar == 'T');
            case 'S': return (seqChar == 'G' || seqChar == 'C');
            case 'W': return (seqChar == 'A' || seqChar == 'T');
            case 'K': return (seqChar == 'G' || seqChar == 'T');
            case 'M': return (seqChar == 'A' || seqChar == 'C');
            case 'B': return (seqChar == 'C' || seqChar == 'G' || seqChar == 'T');
            case 'D': return (seqChar == 'A' || seqChar == 'G' || seqChar == 'T');
            case 'H': return (seqChar == 'A' || seqChar == 'C' || seqChar == 'T');
            case 'V': return (seqChar == 'A' || seqChar == 'C' || seqChar == 'G');
            default:  return false;
        }
    }

    static vector<RestrictionHit> digestRestrictionSites(const string &seq) {
        static const vector<RestrictionEnzyme> enzymes = {
            {"EcoRI",  "GAATTC",   1, "5' sticky"},
            {"BamHI",  "GGATCC",   1, "5' sticky"},
            {"HindIII","AAGCTT",   1, "5' sticky"},
            {"XhoI",   "CTCGAG",   1, "5' sticky"},
            {"NotI",   "GCGGCCGC", 2, "5' sticky"},
            {"PstI",   "CTGCAG",   5, "3' sticky"},
            {"SmaI",   "CCCGGG",   3, "Blunt"},
            {"EcoRV",  "GATATC",   3, "Blunt"},
            {"NdeI",   "CATATG",   2, "5' sticky"},
            {"KpnI",   "GGTACC",   5, "3' sticky"},
            {"SacI",   "GAGCTC",   5, "3' sticky"},
            {"SalI",   "GTCGAC",   1, "5' sticky"},
            {"XbaI",   "TCTAGA",   1, "5' sticky"},
            {"SpeI",   "ACTAGT",   1, "5' sticky"},
            {"NcoI",   "CCATGG",   1, "5' sticky"},
            {"BglII",  "AGATCT",   1, "5' sticky"},
            {"ClaI",   "ATCGAT",   2, "5' sticky"},
            {"PvuII",  "CAGCTG",   3, "Blunt"}
        };

        vector<RestrictionHit> hits;
        int len = static_cast<int>(seq.length());

        for (const auto &enz : enzymes) {
            vector<int> cuts;
            size_t pos = seq.find(enz.site, 0);
            while (pos != string::npos) {
                int cutPos = static_cast<int>(pos) + enz.cutOffset;
                if (cutPos > 0 && cutPos < len) {
                    cuts.push_back(cutPos);
                }
                pos = seq.find(enz.site, pos + 1);
            }
            if (!cuts.empty()) {
                sort(cuts.begin(), cuts.end());
                vector<int> frags;
                int prev = 0;
                for (int c : cuts) {
                    frags.push_back(c - prev);
                    prev = c;
                }
                frags.push_back(len - prev);
                sort(frags.rbegin(), frags.rend());
                hits.push_back({enz.name, enz.site, enz.overhang, cuts, frags});
            }
        }
        return hits;
    }

    static vector<MotifHit> searchMotif(const string &seq, const string &rawPattern, const string &motifName = "Custom Motif") {
        string pattern;
        for (char ch : rawPattern) {
            char up = static_cast<char>(toupper(static_cast<unsigned char>(ch)));
            if (up == 'U') up = 'T';
            if (isIUPACNucleotide(up)) pattern += up;
        }
        vector<MotifHit> hits;
        int len = static_cast<int>(seq.length());
        int plen = static_cast<int>(pattern.length());
        if (plen == 0 || plen > len) return hits;

        // Forward strand (+)
        for (int i = 0; i <= len - plen; i++) {
            bool match = true;
            for (int j = 0; j < plen; j++) {
                if (!iupacMatches(pattern[j], seq[i + j])) {
                    match = false;
                    break;
                }
            }
            if (match) {
                hits.push_back({motifName, pattern, '+', i + 1, seq.substr(i, plen)});
            }
        }

        // Reverse complement strand (-)
        string revComp = StrandOperator::reverseComplement(seq);
        for (int i = 0; i <= len - plen; i++) {
            bool match = true;
            for (int j = 0; j < plen; j++) {
                if (!iupacMatches(pattern[j], revComp[i + j])) {
                    match = false;
                    break;
                }
            }
            if (match) {
                int fwdPos = len - (i + plen) + 1;
                hits.push_back({motifName, pattern, '-', fwdPos, revComp.substr(i, plen)});
            }
        }

        return hits;
    }

    static vector<MotifHit> scanPresetMotifs(const string &seq) {
        static const vector<pair<string, string>> presets = {
            {"TATA Box",          "TATAWAW"},
            {"Pribnow Box (-10)", "TATAAT"},
            {"Kozak Consensus",   "RCCATGG"},
            {"Shine-Dalgarno",    "AGGAGG"},
            {"Poly-A Signal",     "AATAAA"}
        };

        vector<MotifHit> allHits;
        for (const auto &p : presets) {
            auto found = searchMotif(seq, p.second, p.first);
            allHits.insert(allHits.end(), found.begin(), found.end());
        }
        return allHits;
    }

    static vector<CpGIsland> detectCpGIslands(const string &seq, int window = 200, int step = 10) {
        vector<CpGIsland> islands;
        int len = static_cast<int>(seq.length());
        if (len < window) return islands;

        vector<pair<int, int>> rawIntervals;
        for (int i = 0; i <= len - window; i += step) {
            int cCount = 0, gCount = 0, cpgCount = 0;
            for (int j = i; j < i + window; j++) {
                if (seq[j] == 'C') cCount++;
                else if (seq[j] == 'G') gCount++;
                if (j + 1 < i + window && seq[j] == 'C' && seq[j + 1] == 'G') {
                    cpgCount++;
                }
            }
            double gcPct = 100.0 * (cCount + gCount) / window;
            double obsExp = (cCount > 0 && gCount > 0)
                ? (static_cast<double>(cpgCount) * window) / (static_cast<double>(cCount) * gCount)
                : 0.0;

            if (gcPct >= 50.0 && obsExp >= 0.60) {
                if (!rawIntervals.empty() && i <= rawIntervals.back().second) {
                    rawIntervals.back().second = max(rawIntervals.back().second, i + window);
                } else {
                    rawIntervals.push_back({i, i + window});
                }
            }
        }

        for (const auto &iv : rawIntervals) {
            int start = iv.first;
            int end = iv.second;
            int ivLen = end - start;
            int cCount = 0, gCount = 0, cpgCount = 0;
            for (int j = start; j < end; j++) {
                if (seq[j] == 'C') cCount++;
                else if (seq[j] == 'G') gCount++;
                if (j + 1 < end && seq[j] == 'C' && seq[j + 1] == 'G') cpgCount++;
            }
            CpGIsland island;
            island.startPos = start + 1;
            island.endPos = end;
            island.length = ivLen;
            island.gcPercent = 100.0 * (cCount + gCount) / ivLen;
            island.obsExpRatio = (cCount > 0 && gCount > 0)
                ? (static_cast<double>(cpgCount) * ivLen) / (static_cast<double>(cCount) * gCount)
                : 0.0;
            islands.push_back(island);
        }

        return islands;
    }
};

// ============================================================================
// CLASS 7: ProteinAnalyzer
// ============================================================================

class ProteinAnalyzer {
public:
    static double calculateNetCharge(const map<char, int> &counts, double pH) {
        auto get = [&](char aa) {
            auto it = counts.find(aa);
            return (it != counts.end()) ? it->second : 0;
        };

        double pos = 0.0;
        pos += 1.0 / (1.0 + pow(10.0, pH - 9.69));             // N-terminus
        pos += get('K') / (1.0 + pow(10.0, pH - 10.53));       // Lys
        pos += get('R') / (1.0 + pow(10.0, pH - 12.48));       // Arg
        pos += get('H') / (1.0 + pow(10.0, pH - 6.00));        // His

        double neg = 0.0;
        neg += 1.0 / (1.0 + pow(10.0, 2.34 - pH));             // C-terminus
        neg += get('D') / (1.0 + pow(10.0, 3.86 - pH));        // Asp
        neg += get('E') / (1.0 + pow(10.0, 4.25 - pH));        // Glu
        neg += get('C') / (1.0 + pow(10.0, 8.33 - pH));        // Cys
        neg += get('Y') / (1.0 + pow(10.0, 10.07 - pH));       // Tyr

        return pos - neg;
    }

    static double estimateIsoelectricPoint(const map<char, int> &counts) {
        double low = 0.0, high = 14.0;
        for (int i = 0; i < 60; i++) {
            double mid = (low + high) / 2.0;
            if (calculateNetCharge(counts, mid) > 0.0) low = mid;
            else high = mid;
        }
        return (low + high) / 2.0;
    }

    static ProteinStats analyze(const string &rawProtein, const string &sourceLabel) {
        static const unordered_map<char, double> residueMass = {
            {'A', 71.0788},  {'R', 156.1875}, {'N', 114.1038}, {'D', 115.0886},
            {'C', 103.1388}, {'E', 129.1155}, {'Q', 128.1307}, {'G', 57.0519},
            {'H', 137.1411}, {'I', 113.1594}, {'L', 113.1594}, {'K', 128.1741},
            {'M', 131.1926}, {'F', 147.1766}, {'P', 97.1167},  {'S', 87.0782},
            {'T', 101.1051}, {'W', 186.2132}, {'Y', 163.1760}, {'V', 99.1326}
        };

        static const unordered_map<char, double> kyteDoolittle = {
            {'I', 4.5},  {'V', 4.2},  {'L', 3.8},  {'F', 2.8},  {'C', 2.5},
            {'M', 1.9},  {'A', 1.8},  {'G', -0.4}, {'T', -0.7}, {'S', -0.8},
            {'W', -0.9}, {'Y', -1.3}, {'P', -1.6}, {'H', -3.2}, {'E', -3.5},
            {'Q', -3.5}, {'D', -3.5}, {'N', -3.5}, {'K', -3.9}, {'R', -4.5}
        };

        ProteinStats st;
        st.sourceLabel = sourceLabel;

        double massSum = 0.0;
        double gravySum = 0.0;
        int validAA = 0;

        for (char aa : rawProtein) {
            if (aa == '*' || aa == 'X') continue;
            st.sequence += aa;
            st.aaCounts[aa]++;
            if (residueMass.count(aa)) {
                massSum += residueMass.at(aa);
                gravySum += kyteDoolittle.at(aa);
                validAA++;
            }
            if (aa == 'A' || aa == 'V' || aa == 'I' || aa == 'L' || aa == 'M' ||
                aa == 'F' || aa == 'W' || aa == 'P' || aa == 'G') {
                st.nonPolarCount++;
            } else if (aa == 'S' || aa == 'T' || aa == 'C' || aa == 'Y' || aa == 'N' || aa == 'Q') {
                st.polarCount++;
            } else if (aa == 'K' || aa == 'R' || aa == 'H') {
                st.positiveCount++;
            } else if (aa == 'D' || aa == 'E') {
                st.negativeCount++;
            }
        }

        st.length = validAA;
        if (validAA > 0) {
            st.molecularWeightDa = massSum + 18.01528; // Add H2O for terminal groups
            st.molecularWeightKDa = st.molecularWeightDa / 1000.0;
            st.gravyScore = gravySum / validAA;
            st.netChargeAt74 = calculateNetCharge(st.aaCounts, 7.4);
            st.isoelectricPoint = estimateIsoelectricPoint(st.aaCounts);
        }
        return st;
    }
};

// ============================================================================
// CLASS 8: AnalysisPipeline
// ============================================================================

class AnalysisPipeline {
public:
    static AnalysisReport runFullAnalysis(const DNASequence &dna, const TranslationEngine &engine, int minORFaa = 10) {
        AnalysisReport rep;
        rep.dna = dna;
        rep.geneticCode = engine.getGeneticCode();
        rep.composition = CompositionAnalyzer::analyze(dna);
        rep.complementStrand = StrandOperator::complement(dna.sequence);
        rep.reverseComplementStrand = StrandOperator::reverseComplement(dna.sequence);
        rep.mrnaStrand = StrandOperator::transcribeToMRNA(dna.sequence);
        rep.sixFrames = engine.translateAllSixFrames(dna.sequence);
        rep.codonUsage = engine.analyzeCodonUsage(dna.sequence);
        rep.startStopHits = ORFDetector::findStartStopCodons(dna.sequence, engine);
        rep.orfs = ORFDetector::findAllORFs(dna.sequence, engine, minORFaa);

        if (!rep.orfs.empty()) {
            rep.hasLongestORF = true;
            rep.longestORF = rep.orfs[0];
            rep.proteinStats = ProteinAnalyzer::analyze(
                rep.longestORF.protein,
                "Longest ORF (Frame " + frameLabel(rep.longestORF.frame) + ", " +
                to_string(rep.longestORF.startPos) + ".." + to_string(rep.longestORF.endPos) + ")"
            );
        } else {
            rep.hasLongestORF = false;
            string frame1Prot = engine.translateFrame(dna.sequence, 1);
            rep.proteinStats = ProteinAnalyzer::analyze(frame1Prot, "Frame +1 Translation (No complete ORF >= " + to_string(minORFaa) + " aa)");
        }

        rep.restrictionHits = MolecularScanner::digestRestrictionSites(dna.sequence);
        rep.presetMotifHits = MolecularScanner::scanPresetMotifs(dna.sequence);
        rep.cpgIslands = MolecularScanner::detectCpGIslands(dna.sequence);
        return rep;
    }
};

// ============================================================================
// CLASS 9: SimplePDFWriter (Pure C++ Zero-Dependency Multi-Page PDF 1.4)
// ============================================================================

class SimplePDFWriter {
private:
    vector<string> pages;
    ostringstream currentStream;
    double cursorY = 780.0;
    const double pageWidth = 595.0;
    const double pageHeight = 842.0;
    const double marginX = 45.0;
    const double minY = 55.0;

    static string pdfEscape(const string &text) {
        string out;
        out.reserve(text.size() + 8);
        for (unsigned char c : text) {
            if (c == '(' || c == ')' || c == '\\') {
                out += '\\';
                out += static_cast<char>(c);
            } else if (c >= 32 && c <= 126) {
                out += static_cast<char>(c);
            } else {
                out += '?';
            }
        }
        return out;
    }

    void startNewPage() {
        if (!currentStream.str().empty()) {
            pages.push_back(currentStream.str());
            currentStream.str("");
            currentStream.clear();
        }
        cursorY = 785.0;
    }

    void ensureSpace(double needed) {
        if (cursorY - needed < minY) {
            startNewPage();
        }
    }

public:
    SimplePDFWriter() {
        cursorY = 785.0;
    }

    void addBanner(const string &title, const string &subtitle) {
        ensureSpace(75.0);
        // Dark navy header box
        currentStream << "0.10 0.17 0.29 rg\n";
        currentStream << marginX << " " << (cursorY - 52.0) << " " << (pageWidth - 2 * marginX) << " 58 re f\n";

        currentStream << "1 1 1 rg\n";
        currentStream << "BT /F2 15 Tf " << (marginX + 14.0) << " " << (cursorY - 18.0) << " Td (" << pdfEscape(title) << ") Tj ET\n";
        currentStream << "0.82 0.88 0.96 rg\n";
        currentStream << "BT /F1 9 Tf " << (marginX + 14.0) << " " << (cursorY - 36.0) << " Td (" << pdfEscape(subtitle) << ") Tj ET\n";
        currentStream << "0 0 0 rg\n";
        cursorY -= 72.0;
    }

    void addSectionHeader(const string &title) {
        ensureSpace(32.0);
        cursorY -= 6.0;
        currentStream << "0.10 0.25 0.45 rg\n";
        currentStream << "BT /F2 11.5 Tf " << marginX << " " << cursorY << " Td (" << pdfEscape(title) << ") Tj ET\n";
        currentStream << "0.75 0.82 0.90 RG 0.8 w " << marginX << " " << (cursorY - 4.0)
                      << " m " << (pageWidth - marginX) << " " << (cursorY - 4.0) << " l S\n";
        currentStream << "0 0 0 rg\n";
        cursorY -= 18.0;
    }

    void addTextLine(const string &text, bool bold = false, double fontSize = 9.5) {
        ensureSpace(fontSize + 5.0);
        string font = bold ? "/F2" : "/F1";
        currentStream << "0.12 0.14 0.18 rg\n";
        currentStream << "BT " << font << " " << fontSize << " Tf " << marginX << " " << cursorY
                      << " Td (" << pdfEscape(text) << ") Tj ET\n";
        cursorY -= (fontSize + 4.5);
    }

    void addMonoLine(const string &text, double fontSize = 8.2) {
        ensureSpace(fontSize + 4.0);
        currentStream << "0.15 0.15 0.15 rg\n";
        currentStream << "BT /F3 " << fontSize << " Tf " << marginX << " " << cursorY
                      << " Td (" << pdfEscape(text) << ") Tj ET\n";
        cursorY -= (fontSize + 3.8);
    }

    void addWrappedMono(const string &text, size_t maxChars = 90, double fontSize = 8.0) {
        if (text.empty()) {
            addMonoLine("(none)", fontSize);
            return;
        }
        for (size_t i = 0; i < text.size(); i += maxChars) {
            addMonoLine(text.substr(i, maxChars), fontSize);
        }
    }

    void addSpacer(double pts = 6.0) {
        cursorY -= pts;
    }

    bool save(const string &filename) {
        if (!currentStream.str().empty() || pages.empty()) {
            pages.push_back(currentStream.str());
        }

        // Add page footers ("Page X of Y") to each page stream
        size_t totalPages = pages.size();
        for (size_t i = 0; i < totalPages; i++) {
            ostringstream footer;
            footer << "0.5 0.5 0.5 rg\n";
            footer << "BT /F1 8 Tf " << marginX << " 28 Td (Codon Translator & DNA Sequence Analyzer - Offline Report) Tj ET\n";
            footer << "BT /F1 8 Tf " << (pageWidth - marginX - 55.0) << " 28 Td (Page " << (i + 1) << " of " << totalPages << ") Tj ET\n";
            pages[i] += footer.str();
        }

        ofstream out(filename, ios::binary);
        if (!out.is_open()) return false;

        // Object numbering:
        // 1: Catalog
        // 2: Pages
        // 3: Font F1 (Helvetica)
        // 4: Font F2 (Helvetica-Bold)
        // 5: Font F3 (Courier)
        // For each page p (0..totalPages-1):
        //   Page object    = 6 + 2*p
        //   Content stream = 7 + 2*p
        vector<size_t> offsets;
        offsets.push_back(0); // Object 0 dummy

        auto writeObj = [&](const string &body) {
            offsets.push_back(static_cast<size_t>(out.tellp()));
            out << (offsets.size() - 1) << " 0 obj\n" << body << "\nendobj\n";
        };

        out << "%PDF-1.4\n%\xE2\xE3\xCF\xD3\n";

        // 1: Catalog
        writeObj("<< /Type /Catalog /Pages 2 0 R >>");

        // 2: Pages
        ostringstream kids;
        for (size_t p = 0; p < totalPages; p++) {
            kids << (6 + 2 * p) << " 0 R ";
        }
        writeObj("<< /Type /Pages /Kids [ " + kids.str() + "] /Count " + to_string(totalPages) + " >>");

        // 3, 4, 5: Built-in Type1 Fonts
        writeObj("<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica >>");
        writeObj("<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica-Bold >>");
        writeObj("<< /Type /Font /Subtype /Type1 /BaseFont /Courier >>");

        // Page + Content objects
        for (size_t p = 0; p < totalPages; p++) {
            size_t contentObjId = 7 + 2 * p;
            ostringstream pageDict;
            pageDict << "<< /Type /Page /Parent 2 0 R /MediaBox [0 0 " << pageWidth << " " << pageHeight << "] "
                     << "/Resources << /Font << /F1 3 0 R /F2 4 0 R /F3 5 0 R >> >> "
                     << "/Contents " << contentObjId << " 0 R >>";
            writeObj(pageDict.str());

            const string &streamData = pages[p];
            ostringstream contentObj;
            contentObj << "<< /Length " << streamData.size() << " >>\nstream\n" << streamData << "\nendstream";
            writeObj(contentObj.str());
        }

        size_t xrefPos = static_cast<size_t>(out.tellp());
        out << "xref\n0 " << offsets.size() << "\n";
        out << "0000000000 65535 f \n";
        for (size_t i = 1; i < offsets.size(); i++) {
            out << setw(10) << setfill('0') << offsets[i] << " 00000 n \n";
        }
        out << "trailer\n<< /Size " << offsets.size() << " /Root 1 0 R >>\n";
        out << "startxref\n" << xrefPos << "\n%%EOF\n";

        out.close();
        return true;
    }
};

// ============================================================================
// CLASS 10: ReportGenerator (CSV, HTML with Inline SVG, Native PDF)
// ============================================================================

class ReportGenerator {
private:
    static string csvEscape(const string &s) {
        bool needQuotes = false;
        for (char c : s) {
            if (c == ',' || c == '"' || c == '\n' || c == '\r') {
                needQuotes = true;
                break;
            }
        }
        if (!needQuotes) return s;
        string out = "\"";
        for (char c : s) {
            if (c == '"') out += "\"\"";
            else out += c;
        }
        out += "\"";
        return out;
    }

    static string htmlEscape(const string &s) {
        string out;
        out.reserve(s.size());
        for (char c : s) {
            if (c == '&') out += "&amp;";
            else if (c == '<') out += "&lt;";
            else if (c == '>') out += "&gt;";
            else if (c == '"') out += "&quot;";
            else out += c;
        }
        return out;
    }

    static string buildBaseBarSVG(const CompositionStats &st) {
        ostringstream svg;
        svg << "<svg viewBox='0 0 520 170' width='100%' height='170' xmlns='http://www.w3.org/2000/svg'>\n";
        struct Bar { string label; double pct; int count; string color; };
        vector<Bar> bars = {
            {"A", st.pctA, st.countA, "#2563eb"},
            {"T", st.pctT, st.countT, "#dc2626"},
            {"G", st.pctG, st.countG, "#16a34a"},
            {"C", st.pctC, st.countC, "#d97706"},
            {"N/Other", st.pctAmbiguous, st.countAmbiguous, "#64748b"}
        };
        int y = 14;
        for (const auto &b : bars) {
            double w = max(2.0, (b.pct / 100.0) * 320.0);
            svg << "<text x='8' y='" << (y + 15) << "' font-size='12' font-family='sans-serif' fill='#1e293b' font-weight='600'>"
                << b.label << "</text>\n";
            svg << "<rect x='75' y='" << y << "' width='320' height='20' rx='4' fill='#f1f5f9'/>\n";
            svg << "<rect x='75' y='" << y << "' width='" << formatDouble(w, 1) << "' height='20' rx='4' fill='" << b.color << "'/>\n";
            svg << "<text x='405' y='" << (y + 15) << "' font-size='11' font-family='monospace' fill='#334155'>"
                << b.count << " (" << formatDouble(b.pct, 2) << "%)</text>\n";
            y += 30;
        }
        svg << "</svg>\n";
        return svg.str();
    }

    static string buildGCProfileSVG(const vector<WindowPoint> &profile) {
        if (profile.empty()) return "<p>No GC profile data available.</p>";
        ostringstream svg;
        const double W = 540.0, H = 180.0, padL = 42.0, padR = 16.0, padT = 16.0, padB = 28.0;
        double plotW = W - padL - padR;
        double plotH = H - padT - padB;

        svg << "<svg viewBox='0 0 540 180' width='100%' height='180' xmlns='http://www.w3.org/2000/svg'>\n";
        svg << "<rect x='" << padL << "' y='" << padT << "' width='" << plotW << "' height='" << plotH << "' fill='#f8fafc' stroke='#cbd5e1'/>\n";
        // 50% dashed line
        double y50 = padT + plotH * 0.5;
        svg << "<line x1='" << padL << "' y1='" << y50 << "' x2='" << (W - padR) << "' y2='" << y50
            << "' stroke='#94a3b8' stroke-dasharray='4,4'/>\n";
        svg << "<text x='6' y='" << (padT + 8) << "' font-size='10' fill='#64748b'>100%</text>\n";
        svg << "<text x='10' y='" << (y50 + 4) << "' font-size='10' fill='#64748b'>50%</text>\n";
        svg << "<text x='16' y='" << (padT + plotH) << "' font-size='10' fill='#64748b'>0%</text>\n";

        ostringstream pts;
        size_t n = profile.size();
        for (size_t i = 0; i < n; i++) {
            double x = padL + (n > 1 ? (plotW * i / (n - 1)) : plotW * 0.5);
            double y = padT + plotH * (1.0 - profile[i].gcPercent / 100.0);
            pts << formatDouble(x, 1) << "," << formatDouble(y, 1) << " ";
        }
        if (n > 1) {
            svg << "<polyline fill='none' stroke='#0f766e' stroke-width='2.2' points='" << pts.str() << "'/>\n";
        } else {
            double x = padL + plotW * 0.5;
            double y = padT + plotH * (1.0 - profile[0].gcPercent / 100.0);
            svg << "<circle cx='" << formatDouble(x, 1) << "' cy='" << formatDouble(y, 1) << "' r='4' fill='#0f766e'/>\n";
        }
        svg << "<text x='" << padL << "' y='" << (H - 6) << "' font-size='10' fill='#64748b'>1 bp</text>\n";
        svg << "<text x='" << (W - padR - 45) << "' y='" << (H - 6) << "' font-size='10' fill='#64748b'>"
            << profile.back().end << " bp</text>\n";
        svg << "</svg>\n";
        return svg.str();
    }

public:
    static bool exportCSV(const AnalysisReport &rep, const string &filename) {
        ofstream out(filename);
        if (!out.is_open()) return false;

        out << "Section,Metric,Value,Details\n";
        out << "Sequence Summary,Accession," << csvEscape(rep.dna.accession) << "," << csvEscape(rep.dna.description) << "\n";
        out << "Sequence Summary,Length (bp)," << rep.composition.length << ",Complete codons: " << rep.composition.completeCodons << "\n";
        out << "Sequence Summary,Genetic Code," << csvEscape(geneticCodeName(rep.geneticCode)) << ",\n";
        out << "Sequence Summary,RNA Normalized," << (rep.dna.rnaConverted ? "Yes (U->T)" : "No") << ",\n";

        out << "\nNucleotide Composition,Base,Count,Percentage\n";
        out << "Nucleotide Composition,A," << rep.composition.countA << "," << formatDouble(rep.composition.pctA) << "%\n";
        out << "Nucleotide Composition,T," << rep.composition.countT << "," << formatDouble(rep.composition.pctT) << "%\n";
        out << "Nucleotide Composition,G," << rep.composition.countG << "," << formatDouble(rep.composition.pctG) << "%\n";
        out << "Nucleotide Composition,C," << rep.composition.countC << "," << formatDouble(rep.composition.pctC) << "%\n";
        out << "Nucleotide Composition,Ambiguous (IUPAC)," << rep.composition.countAmbiguous << "," << formatDouble(rep.composition.pctAmbiguous) << "%\n";

        out << "\nGC & Tm Metrics,Metric,Value,Formula / Note\n";
        out << "GC & Tm Metrics,GC Content," << formatDouble(rep.composition.gcPercent) << "%,Canonical bases\n";
        out << "GC & Tm Metrics,AT Content," << formatDouble(rep.composition.atPercent) << "%,Canonical bases\n";
        out << "GC & Tm Metrics,AT/GC Ratio," << formatDouble(rep.composition.atGcRatio, 3) << ",\n";
        out << "GC & Tm Metrics,GC Skew," << formatDouble(rep.composition.gcSkew, 4) << ",(G-C)/(G+C)\n";
        out << "GC & Tm Metrics,AT Skew," << formatDouble(rep.composition.atSkew, 4) << ",(A-T)/(A+T)\n";
        out << "GC & Tm Metrics,Melting Temp (Tm)," << formatDouble(rep.composition.tmValue, 2) << " C," << csvEscape(rep.composition.tmMethod) << "\n";

        out << "\nOpen Reading Frames,Frame,Start..End (bp),Length (bp / aa),Protein\n";
        if (rep.orfs.empty()) {
            out << "Open Reading Frames,None,N/A,0,No complete ORFs met threshold\n";
        } else {
            for (const auto &o : rep.orfs) {
                out << "Open Reading Frames," << frameLabel(o.frame) << ","
                    << o.startPos << ".." << o.endPos << ","
                    << o.lengthBP << " bp / " << o.lengthAA << " aa,"
                    << csvEscape(o.protein) << "\n";
            }
        }

        out << "\nProtein Properties,Metric,Value,Source\n";
        out << "Protein Properties,Length (aa)," << rep.proteinStats.length << "," << csvEscape(rep.proteinStats.sourceLabel) << "\n";
        out << "Protein Properties,Molecular Weight," << formatDouble(rep.proteinStats.molecularWeightKDa, 2) << " kDa,"
            << formatDouble(rep.proteinStats.molecularWeightDa, 2) << " Da\n";
        out << "Protein Properties,Estimated pI," << formatDouble(rep.proteinStats.isoelectricPoint, 2) << ",Net charge @ pH 7.4: "
            << formatDouble(rep.proteinStats.netChargeAt74, 2) << "\n";
        out << "Protein Properties,GRAVY Hydrophobicity," << formatDouble(rep.proteinStats.gravyScore, 3) << ",Kyte-Doolittle scale\n";

        out << "\nRestriction Digest,Enzyme,Site,Overhang,Cut Positions,Fragment Sizes (bp)\n";
        for (const auto &r : rep.restrictionHits) {
            ostringstream cPos, fSizes;
            for (size_t i = 0; i < r.cutPositions.size(); i++) {
                if (i) cPos << "; ";
                cPos << r.cutPositions[i];
            }
            for (size_t i = 0; i < r.fragmentSizes.size(); i++) {
                if (i) fSizes << "; ";
                fSizes << r.fragmentSizes[i];
            }
            out << "Restriction Digest," << r.enzymeName << "," << r.site << ","
                << csvEscape(r.overhang) << "," << csvEscape(cPos.str()) << "," << csvEscape(fSizes.str()) << "\n";
        }

        out << "\nRegulatory Motifs,Motif,Pattern,Strand,Position,Matched\n";
        for (const auto &m : rep.presetMotifHits) {
            out << "Regulatory Motifs," << csvEscape(m.motifName) << "," << m.pattern << ","
                << m.strand << "," << m.position << "," << m.matchedSeq << "\n";
        }

        out << "\nCpG Islands,Start,End,Length (bp),GC%,Obs/Exp Ratio\n";
        for (const auto &cpg : rep.cpgIslands) {
            out << "CpG Islands," << cpg.startPos << "," << cpg.endPos << "," << cpg.length << ","
                << formatDouble(cpg.gcPercent) << "%," << formatDouble(cpg.obsExpRatio, 3) << "\n";
        }

        out << "\nCodon Usage,Codon,Amino Acid,Count,Freq/1000,RSCU\n";
        for (const auto &cu : rep.codonUsage) {
            if (cu.count > 0) {
                out << "Codon Usage," << cu.codon << "," << cu.aminoAcid << "," << cu.count << ","
                    << formatDouble(cu.frequencyPer1000, 2) << "," << formatDouble(cu.rscu, 3) << "\n";
            }
        }

        out.close();
        return true;
    }

    static bool exportHTML(const AnalysisReport &rep, const string &filename) {
        ofstream out(filename);
        if (!out.is_open()) return false;

        out << "<!DOCTYPE html>\n<html lang='en'>\n<head>\n<meta charset='UTF-8'>\n"
            << "<meta name='viewport' content='width=device-width, initial-scale=1.0'>\n"
            << "<title>DNA Sequence Analysis Report - " << htmlEscape(rep.dna.accession) << "</title>\n"
            << "<style>\n"
            << "body{font-family:-apple-system,BlinkMacSystemFont,'Segoe UI',Roboto,sans-serif;background:#f8fafc;color:#1e293b;margin:0;padding:24px;line-height:1.5;}\n"
            << ".container{max-width:1040px;margin:0 auto;}\n"
            << ".hero{background:linear-gradient(135deg,#0f172a,#1e3a5f);color:#fff;padding:24px 28px;border-radius:12px;margin-bottom:20px;}\n"
            << ".hero h1{margin:0 0 6px;font-size:22px;}\n"
            << ".hero p{margin:0;color:#cbd5e1;font-size:13px;}\n"
            << ".grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(180px,1fr));gap:14px;margin-bottom:20px;}\n"
            << ".kpi{background:#fff;border:1px solid #e2e8f0;border-radius:10px;padding:14px 16px;}\n"
            << ".kpi .lbl{font-size:12px;color:#64748b;text-transform:uppercase;letter-spacing:0.04em;}\n"
            << ".kpi .val{font-size:22px;font-weight:700;color:#0f172a;margin-top:4px;}\n"
            << ".card{background:#fff;border:1px solid #e2e8f0;border-radius:10px;padding:18px 20px;margin-bottom:18px;}\n"
            << ".card h2{margin:0 0 12px;font-size:16px;color:#0f172a;border-bottom:1px solid #e2e8f0;padding-bottom:6px;}\n"
            << ".charts{display:grid;grid-template-columns:repeat(auto-fit,minmax(320px,1fr));gap:18px;}\n"
            << "table{width:100%;border-collapse:collapse;font-size:13px;}\n"
            << "th,td{text-align:left;padding:7px 10px;border-bottom:1px solid #e2e8f0;}\n"
            << "th{background:#f1f5f9;color:#334155;font-weight:600;}\n"
            << ".mono{font-family:'SFMono-Regular',Consolas,monospace;font-size:12px;word-break:break-all;background:#f8fafc;padding:10px;border-radius:6px;border:1px solid #e2e8f0;}\n"
            << ".badge{display:inline-block;padding:2px 8px;border-radius:999px;font-size:11px;font-weight:600;background:#e0f2fe;color:#0369a1;}\n"
            << "</style>\n</head>\n<body>\n<div class='container'>\n";

        out << "<div class='hero'><h1>DNA Sequence Analysis Report</h1>"
            << "<p>Sequence: <strong>" << htmlEscape(rep.dna.header) << "</strong> | "
            << "Code: " << htmlEscape(geneticCodeName(rep.geneticCode)) << " | Generated: " << currentTimestamp() << "</p></div>\n";

        out << "<div class='grid'>"
            << "<div class='kpi'><div class='lbl'>Length</div><div class='val'>" << rep.composition.length << " bp</div></div>"
            << "<div class='kpi'><div class='lbl'>GC Content</div><div class='val'>" << formatDouble(rep.composition.gcPercent) << "%</div></div>"
            << "<div class='kpi'><div class='lbl'>Melting Temp (Tm)</div><div class='val'>" << formatDouble(rep.composition.tmValue) << " &deg;C</div></div>"
            << "<div class='kpi'><div class='lbl'>ORFs Detected</div><div class='val'>" << rep.orfs.size() << "</div></div>"
            << "<div class='kpi'><div class='lbl'>Protein MW / pI</div><div class='val'>"
            << formatDouble(rep.proteinStats.molecularWeightKDa) << " kDa / " << formatDouble(rep.proteinStats.isoelectricPoint) << "</div></div>"
            << "</div>\n";

        // Charts
        out << "<div class='charts'>\n"
            << "<div class='card'><h2>Nucleotide Composition</h2>" << buildBaseBarSVG(rep.composition)
            << "<p style='font-size:12px;color:#475569;'>AT/GC Ratio: <strong>" << formatDouble(rep.composition.atGcRatio, 3)
            << "</strong> | GC Skew: <strong>" << formatDouble(rep.composition.gcSkew, 4)
            << "</strong> | AT Skew: <strong>" << formatDouble(rep.composition.atSkew, 4) << "</strong></p></div>\n"
            << "<div class='card'><h2>Sliding-Window GC% Profile</h2>" << buildGCProfileSVG(rep.composition.gcProfile)
            << "<p style='font-size:12px;color:#475569;'>Tm Method: " << htmlEscape(rep.composition.tmMethod) << "</p></div>\n"
            << "</div>\n";

        // ORFs
        out << "<div class='card'><h2>Open Reading Frames (6-Frame Scan)</h2>";
        if (rep.orfs.empty()) {
            out << "<p>No complete in-frame ORFs met the minimum amino acid length threshold.</p>";
        } else {
            out << "<table><tr><th>Rank</th><th>Frame</th><th>Coordinates (bp)</th><th>Length</th><th>Protein Preview</th></tr>";
            for (size_t i = 0; i < rep.orfs.size() && i < 20; i++) {
                const auto &o = rep.orfs[i];
                string prev = o.protein.size() > 45 ? (o.protein.substr(0, 45) + "...") : o.protein;
                out << "<tr><td>#" << (i + 1) << "</td><td><span class='badge'>" << frameLabel(o.frame) << "</span></td>"
                    << "<td>" << o.startPos << " .. " << o.endPos << "</td>"
                    << "<td>" << o.lengthBP << " bp (" << o.lengthAA << " aa)</td>"
                    << "<td style='font-family:monospace'>" << htmlEscape(prev) << "</td></tr>";
            }
            out << "</table>";
        }
        out << "</div>\n";

        // Protein Properties
        out << "<div class='card'><h2>Translated Protein Physicochemical Properties</h2>"
            << "<p style='font-size:13px;color:#475569;'>Source: <strong>" << htmlEscape(rep.proteinStats.sourceLabel) << "</strong></p>"
            << "<table><tr><th>Length</th><th>Molecular Weight</th><th>Estimated pI</th><th>Net Charge (pH 7.4)</th><th>GRAVY Score</th><th>Residue Classes</th></tr>"
            << "<tr><td>" << rep.proteinStats.length << " aa</td>"
            << "<td>" << formatDouble(rep.proteinStats.molecularWeightKDa) << " kDa (" << formatDouble(rep.proteinStats.molecularWeightDa, 1) << " Da)</td>"
            << "<td>" << formatDouble(rep.proteinStats.isoelectricPoint) << "</td>"
            << "<td>" << formatDouble(rep.proteinStats.netChargeAt74) << "</td>"
            << "<td>" << formatDouble(rep.proteinStats.gravyScore, 3) << "</td>"
            << "<td>Non-polar: " << rep.proteinStats.nonPolarCount << ", Polar: " << rep.proteinStats.polarCount
            << ", Basic (+): " << rep.proteinStats.positiveCount << ", Acidic (-): " << rep.proteinStats.negativeCount << "</td></tr></table></div>\n";

        // Restriction Digestion
        out << "<div class='card'><h2>In Silico Restriction Enzyme Digestion</h2>";
        if (rep.restrictionHits.empty()) {
            out << "<p>No cut sites found among the 18 standard restriction enzymes.</p>";
        } else {
            out << "<table><tr><th>Enzyme</th><th>Site</th><th>Overhang</th><th>Cut Sites (bp)</th><th>Fragment Sizes (bp)</th></tr>";
            for (const auto &r : rep.restrictionHits) {
                out << "<tr><td><strong>" << r.enzymeName << "</strong></td><td style='font-family:monospace'>" << r.site
                    << "</td><td>" << r.overhang << "</td><td>";
                for (size_t i = 0; i < r.cutPositions.size(); i++) out << (i ? ", " : "") << r.cutPositions[i];
                out << "</td><td>";
                for (size_t i = 0; i < r.fragmentSizes.size(); i++) out << (i ? ", " : "") << r.fragmentSizes[i];
                out << "</td></tr>";
            }
            out << "</table>";
        }
        out << "</div>\n";

        // Regulatory Motifs & CpG Islands
        out << "<div class='card'><h2>Regulatory Motifs &amp; CpG Islands</h2>";
        if (rep.presetMotifHits.empty()) {
            out << "<p>No preset regulatory motifs detected.</p>";
        } else {
            out << "<table><tr><th>Motif</th><th>Pattern</th><th>Strand</th><th>Position (bp)</th><th>Matched Sequence</th></tr>";
            for (size_t i = 0; i < rep.presetMotifHits.size() && i < 40; i++) {
                const auto &m = rep.presetMotifHits[i];
                out << "<tr><td>" << htmlEscape(m.motifName) << "</td><td style='font-family:monospace'>" << m.pattern
                    << "</td><td>" << m.strand << "</td><td>" << m.position
                    << "</td><td style='font-family:monospace'>" << m.matchedSeq << "</td></tr>";
            }
            out << "</table>";
        }
        if (rep.cpgIslands.empty()) {
            out << "<p style='margin-top:10px;color:#475569;'>CpG Islands: None detected (requires >=200 bp window, GC >=50%, Obs/Exp >=0.60).</p>";
        } else {
            out << "<h3 style='margin-top:14px;font-size:14px;'>Detected CpG Islands</h3>"
                << "<table><tr><th>Start..End (bp)</th><th>Length</th><th>GC%</th><th>Obs/Exp Ratio</th></tr>";
            for (const auto &cpg : rep.cpgIslands) {
                out << "<tr><td>" << cpg.startPos << " .. " << cpg.endPos << "</td><td>" << cpg.length << " bp</td><td>"
                    << formatDouble(cpg.gcPercent) << "%</td><td>" << formatDouble(cpg.obsExpRatio, 3) << "</td></tr>";
            }
            out << "</table>";
        }
        out << "</div>\n";

        // 6-Frame Translation preview
        out << "<div class='card'><h2>6-Frame Translation Preview</h2>";
        for (const auto &ft : rep.sixFrames) {
            string p = ft.protein.size() > 180 ? (ft.protein.substr(0, 180) + " ... [" + to_string(ft.protein.size()) + " aa total]") : ft.protein;
            out << "<p style='margin:6px 0 3px;font-size:12px;font-weight:600;'>Frame " << frameLabel(ft.frame) << "</p>"
                << "<div class='mono'>" << htmlEscape(p) << "</div>";
        }
        out << "</div>\n";

        out << "</div></body></html>\n";
        out.close();
        return true;
    }

    static bool exportPDF(const AnalysisReport &rep, const string &filename) {
        SimplePDFWriter pdf;
        pdf.addBanner(
            "DNA Sequence Analysis Report",
            "Accession: " + rep.dna.accession + "  |  " + geneticCodeName(rep.geneticCode) + "  |  " + currentTimestamp()
        );

        pdf.addSectionHeader("1. Sequence Summary & Nucleotide Composition");
        pdf.addTextLine("Header: " + rep.dna.header.substr(0, 88));
        pdf.addTextLine("Length: " + to_string(rep.composition.length) + " bp   |   Complete Codons: " +
                        to_string(rep.composition.completeCodons) + "   |   Ambiguous Bases: " +
                        to_string(rep.composition.countAmbiguous));
        pdf.addMonoLine("A: " + to_string(rep.composition.countA) + " (" + formatDouble(rep.composition.pctA) + "%)   "
                        "T: " + to_string(rep.composition.countT) + " (" + formatDouble(rep.composition.pctT) + "%)   "
                        "G: " + to_string(rep.composition.countG) + " (" + formatDouble(rep.composition.pctG) + "%)   "
                        "C: " + to_string(rep.composition.countC) + " (" + formatDouble(rep.composition.pctC) + "%)");
        pdf.addTextLine("GC Content: " + formatDouble(rep.composition.gcPercent) + "%   |   AT Content: " +
                        formatDouble(rep.composition.atPercent) + "%   |   AT/GC Ratio: " +
                        formatDouble(rep.composition.atGcRatio, 3));
        pdf.addTextLine("GC Skew: " + formatDouble(rep.composition.gcSkew, 4) + "   |   AT Skew: " +
                        formatDouble(rep.composition.atSkew, 4) + "   |   Tm: " +
                        formatDouble(rep.composition.tmValue) + " C (" + rep.composition.tmMethod + ")");

        pdf.addSectionHeader("2. Open Reading Frames (6-Frame Scan)");
        if (rep.orfs.empty()) {
            pdf.addTextLine("No complete in-frame ORFs met the minimum amino acid threshold.");
        } else {
            pdf.addTextLine("Total ORFs found: " + to_string(rep.orfs.size()) + " (showing top entries sorted by length):");
            pdf.addMonoLine("Rank  Frame  Coordinates        Length (bp / aa)   Protein Preview");
            for (size_t i = 0; i < rep.orfs.size() && i < 15; i++) {
                const auto &o = rep.orfs[i];
                ostringstream row;
                string prev = o.protein.size() > 32 ? (o.protein.substr(0, 32) + "...") : o.protein;
                row << left << setw(6) << ("#" + to_string(i + 1))
                    << setw(7) << frameLabel(o.frame)
                    << setw(19) << (to_string(o.startPos) + ".." + to_string(o.endPos))
                    << setw(19) << (to_string(o.lengthBP) + " / " + to_string(o.lengthAA))
                    << prev;
                pdf.addMonoLine(row.str());
            }
        }

        pdf.addSectionHeader("3. Translated Protein Physicochemical Properties");
        pdf.addTextLine("Source: " + rep.proteinStats.sourceLabel);
        pdf.addTextLine("Length: " + to_string(rep.proteinStats.length) + " aa   |   Molecular Weight: " +
                        formatDouble(rep.proteinStats.molecularWeightKDa) + " kDa (" +
                        formatDouble(rep.proteinStats.molecularWeightDa, 1) + " Da)");
        pdf.addTextLine("Estimated pI: " + formatDouble(rep.proteinStats.isoelectricPoint) +
                        "   |   Net Charge (pH 7.4): " + formatDouble(rep.proteinStats.netChargeAt74) +
                        "   |   GRAVY: " + formatDouble(rep.proteinStats.gravyScore, 3));
        pdf.addTextLine("Residue Classes -> Non-polar: " + to_string(rep.proteinStats.nonPolarCount) +
                        ", Polar: " + to_string(rep.proteinStats.polarCount) +
                        ", Basic (+): " + to_string(rep.proteinStats.positiveCount) +
                        ", Acidic (-): " + to_string(rep.proteinStats.negativeCount));

        pdf.addSectionHeader("4. In Silico Restriction Enzyme Digestion");
        if (rep.restrictionHits.empty()) {
            pdf.addTextLine("No restriction cut sites detected among the 18 standard enzymes.");
        } else {
            pdf.addMonoLine("Enzyme    Site      Overhang   Cuts                 Fragments (bp)");
            for (const auto &r : rep.restrictionHits) {
                ostringstream cuts, frags, row;
                for (size_t i = 0; i < r.cutPositions.size() && i < 5; i++) cuts << (i ? "," : "") << r.cutPositions[i];
                if (r.cutPositions.size() > 5) cuts << "...";
                for (size_t i = 0; i < r.fragmentSizes.size() && i < 6; i++) frags << (i ? "," : "") << r.fragmentSizes[i];
                if (r.fragmentSizes.size() > 6) frags << "...";
                row << left << setw(10) << r.enzymeName << setw(10) << r.site << setw(11) << r.overhang
                    << setw(21) << cuts.str() << frags.str();
                pdf.addMonoLine(row.str());
            }
        }

        pdf.addSectionHeader("5. Regulatory Motifs & CpG Islands");
        if (rep.presetMotifHits.empty()) {
            pdf.addTextLine("Regulatory Motifs: None detected among preset elements.");
        } else {
            pdf.addMonoLine("Motif                Pattern   Strand  Pos       Matched");
            for (size_t i = 0; i < rep.presetMotifHits.size() && i < 20; i++) {
                const auto &m = rep.presetMotifHits[i];
                ostringstream row;
                row << left << setw(21) << m.motifName << setw(10) << m.pattern
                    << setw(8) << m.strand << setw(10) << m.position << m.matchedSeq;
                pdf.addMonoLine(row.str());
            }
        }
        if (rep.cpgIslands.empty()) {
            pdf.addTextLine("CpG Islands: None detected (requires >=200 bp window, GC >=50%, Obs/Exp >=0.60).");
        } else {
            for (const auto &cpg : rep.cpgIslands) {
                pdf.addMonoLine("CpG Island: " + to_string(cpg.startPos) + ".." + to_string(cpg.endPos) +
                                " (" + to_string(cpg.length) + " bp)  GC=" + formatDouble(cpg.gcPercent) +
                                "%  Obs/Exp=" + formatDouble(cpg.obsExpRatio, 3));
            }
        }

        pdf.addSectionHeader("6. 6-Frame Translation Preview");
        for (const auto &ft : rep.sixFrames) {
            pdf.addTextLine("Frame " + frameLabel(ft.frame) + " (" + to_string(ft.protein.size()) + " aa):", true, 9.0);
            string preview = ft.protein.size() > 270 ? (ft.protein.substr(0, 270) + "...") : ft.protein;
            pdf.addWrappedMono(preview, 88, 8.0);
        }

        return pdf.save(filename);
    }

    static void exportAll(const AnalysisReport &rep, const string &baseName) {
        bool okCsv = exportCSV(rep, baseName + ".csv");
        bool okHtml = exportHTML(rep, baseName + ".html");
        bool okPdf = exportPDF(rep, baseName + ".pdf");
        cout << "\n--- Export Results ---\n";
        cout << "CSV  : " << (okCsv  ? (baseName + ".csv  [Saved]")  : "Failed") << "\n";
        cout << "HTML : " << (okHtml ? (baseName + ".html [Saved]")  : "Failed") << "\n";
        cout << "PDF  : " << (okPdf  ? (baseName + ".pdf  [Saved]")  : "Failed") << "\n";
    }
};

// ============================================================================
// CLASS 11: CLIController (Interactive Menu + Command-Line Flag Mode)
// ============================================================================

class CLIController {
private:
    vector<DNASequence> records;
    size_t activeIndex = 0;
    TranslationEngine engine;
    int minORFaa = 10;
    bool reportExported = false;

    static int readInt(const string &prompt) {
        int val;
        while (true) {
            cout << prompt;
            if (cin >> val) {
                cin.ignore(numeric_limits<streamsize>::max(), '\n');
                return val;
            }
            cin.clear();
            cin.ignore(numeric_limits<streamsize>::max(), '\n');
            cout << "Invalid input. Please enter a valid number.\n";
        }
    }

    static string readLine(const string &prompt) {
        cout << prompt;
        string s;
        getline(cin, s);
        return trimString(s);
    }

    const DNASequence &activeSeq() const { return records[activeIndex]; }

    void printSequencePreview(const string &label, const string &seq, size_t maxLen = 120) const {
        cout << label << ": ";
        if (seq.size() <= maxLen) {
            cout << seq << "\n";
        } else {
            cout << seq.substr(0, maxLen) << "... [" << seq.size() << " chars total]\n";
        }
    }

    bool loadSequencesInteractive() {
        cout << "\n--- Input Mode ---\n";
        cout << "1. Paste FASTA sequence(s) directly\n";
        cout << "2. Load local FASTA file (.fasta / .fa / .fna)\n";
        int mode = readInt("Select input mode (1-2): ");

        vector<DNASequence> loaded;
        if (mode == 2) {
            string path = readLine("Enter FASTA file path: ");
            loaded = FastaParser::loadFromFile(path);
            if (loaded.empty()) {
                cout << "\nCould not read any valid DNA sequence from: " << path << "\n";
                return false;
            }
        } else {
            loaded = FastaParser::loadFromStdin();
        }

        records.clear();
        for (const auto &r : loaded) {
            if (r.isValid()) records.push_back(r);
        }

        if (records.empty()) {
            cout << "\nInvalid DNA sequence! No valid DNA sequence was found.\n";
            return false;
        }

        activeIndex = 0;
        if (records.size() > 1) {
            cout << "\nLoaded " << records.size() << " FASTA records:\n";
            for (size_t i = 0; i < records.size(); i++) {
                cout << "  " << (i + 1) << ". " << records[i].accession
                     << " (" << records[i].getLength() << " bp)\n";
            }
            int pick = readInt("Select record number to analyze (1-" + to_string(records.size()) + "): ");
            if (pick >= 1 && pick <= static_cast<int>(records.size())) {
                activeIndex = static_cast<size_t>(pick - 1);
            }
        }

        const auto &seq = activeSeq();
        cout << "\nDNA sequence successfully loaded: " << seq.accession << " (" << seq.getLength() << " bp)\n";
        if (seq.rnaConverted) {
            cout << "[Note] RNA uracil ('U') bases were automatically normalized to 'T'.\n";
        }
        if (seq.ambiguousCount > 0) {
            cout << "[Warning] " << seq.ambiguousCount
                 << " ambiguous IUPAC base(s) preserved to prevent reading-frame shifts.\n";
        }
        reportExported = false;
        return true;
    }

    void handleChoice1_Composition() {
        const auto &dna = activeSeq();
        auto st = CompositionAnalyzer::analyze(dna);

        cout << "\n=== 1. Sequence Overview & Composition ===\n";
        cout << "Header          : " << dna.header << "\n";
        cout << "Length          : " << st.length << " nucleotides\n";
        cout << "Complete codons : " << st.completeCodons << "\n";
        printSequencePreview("DNA Sequence    ", dna.sequence);

        cout << "\n--- Nucleotide Counts & Percentages ---\n";
        cout << fixed << setprecision(2);
        cout << "A = " << setw(6) << st.countA << " (" << st.pctA << "%)\n";
        cout << "T = " << setw(6) << st.countT << " (" << st.pctT << "%)\n";
        cout << "G = " << setw(6) << st.countG << " (" << st.pctG << "%)\n";
        cout << "C = " << setw(6) << st.countC << " (" << st.pctC << "%)\n";
        if (st.countAmbiguous > 0) {
            cout << "Ambiguous = " << st.countAmbiguous << " (" << st.pctAmbiguous << "%)\n";
        }

        cout << "\n--- GC/AT Analytics & Melting Temperature ---\n";
        cout << "GC Content  : " << st.gcPercent << "%\n";
        cout << "AT Content  : " << st.atPercent << "%\n";
        cout << "AT/GC Ratio : " << setprecision(3) << st.atGcRatio << "\n";
        cout << "GC Skew     : " << setprecision(4) << st.gcSkew << "\n";
        cout << "AT Skew     : " << setprecision(4) << st.atSkew << "\n";
        cout << "Melting Tm  : " << setprecision(2) << st.tmValue << " C  [" << st.tmMethod << "]\n";

        string ans = readLine("\nRun custom sliding-window GC% scan? (y/n): ");
        if (!ans.empty() && tolower(static_cast<unsigned char>(ans[0])) == 'y') {
            int win = readInt("Window size (bp, e.g. 50): ");
            int step = readInt("Step size (bp, e.g. 25): ");
            auto prof = CompositionAnalyzer::slidingWindowGC(dna.sequence, win, step);
            cout << "\n--- Sliding-Window GC% Profile ---\n";
            for (size_t i = 0; i < prof.size() && i < 30; i++) {
                cout << setw(6) << prof[i].start << ".." << left << setw(6) << prof[i].end
                     << right << " : " << fixed << setprecision(2) << prof[i].gcPercent << "%\n";
            }
            if (prof.size() > 30) {
                cout << "... (" << prof.size() << " windows total; export HTML/CSV for full profile)\n";
            }
        }
    }

    void handleChoice2_Strands() {
        const auto &seq = activeSeq().sequence;
        cout << "\n=== 2. Strand Operations & Sequence Utilities ===\n";
        cout << "1. Complement strand (3'->5')\n";
        cout << "2. Reverse Complement strand (5'->3')\n";
        cout << "3. mRNA Transcript (T -> U)\n";
        cout << "4. Extract subsequence (start..end)\n";
        int sub = readInt("Select sub-option (1-4): ");

        if (sub == 1) {
            printSequencePreview("\nComplement (3'->5')", StrandOperator::complement(seq), 300);
        } else if (sub == 2) {
            printSequencePreview("\nReverse Complement (5'->3')", StrandOperator::reverseComplement(seq), 300);
        } else if (sub == 3) {
            printSequencePreview("\nmRNA Transcript (5'->3')", StrandOperator::transcribeToMRNA(seq), 300);
        } else if (sub == 4) {
            int s = readInt("Start coordinate (1-based): ");
            int e = readInt("End coordinate (1-based): ");
            string subSeq = StrandOperator::slice(seq, s, e);
            if (subSeq.empty()) {
                cout << "Invalid coordinate range (valid: 1.." << seq.length() << ").\n";
            } else {
                cout << "\nSubsequence (" << s << ".." << e << ", " << subSeq.length() << " bp):\n" << subSeq << "\n";
            }
        } else {
            cout << "Invalid sub-option.\n";
        }
    }

    void handleChoice3_Codons() {
        const auto &seq = activeSeq().sequence;
        cout << "\n=== 3. Codon Display & Codon Usage (RSCU) ===\n";
        cout << "1. Display triplets for reading frame (+1, +2, or +3)\n";
        cout << "2. Full 64-codon frequency & RSCU table (Frame +1)\n";
        int sub = readInt("Select sub-option (1-2): ");

        if (sub == 1) {
            int frame = readInt("Select frame (1, 2, or 3): ");
            if (frame < 1 || frame > 3) frame = 1;
            auto codons = engine.extractCodons(seq, frame);
            cout << "\n--- Codons (Frame +" << frame << ", " << codons.size() << " codons) ---\n";
            for (size_t i = 0; i < codons.size(); i++) {
                cout << codons[i] << " ";
                if ((i + 1) % 15 == 0) cout << "\n";
            }
            cout << "\n";
        } else if (sub == 2) {
            auto table = engine.analyzeCodonUsage(seq);
            cout << "\n--- Codon Usage & RSCU (" << geneticCodeName(engine.getGeneticCode()) << ") ---\n";
            cout << left << setw(8) << "Codon" << setw(6) << "AA" << setw(8) << "Count"
                 << setw(12) << "Freq/1000" << "RSCU\n";
            cout << string(42, '-') << "\n";
            for (const auto &e : table) {
                if (e.count > 0) {
                    cout << left << setw(8) << e.codon << setw(6) << e.aminoAcid
                         << setw(8) << e.count << setw(12) << formatDouble(e.frequencyPer1000, 2)
                         << formatDouble(e.rscu, 3) << "\n";
                }
            }
        } else {
            cout << "Invalid sub-option.\n";
        }
    }

    void handleChoice4_Translation() {
        const auto &seq = activeSeq().sequence;
        cout << "\n=== 4. DNA-to-Protein Translation ===\n";
        cout << "Active Genetic Code: " << geneticCodeName(engine.getGeneticCode()) << "\n";
        cout << "1. Translate Frame +1\n";
        cout << "2. Full 6-Frame Translation (+1, +2, +3, -1, -2, -3)\n";
        cout << "3. Switch NCBI Genetic Code Table\n";
        int sub = readInt("Select sub-option (1-3): ");

        if (sub == 1) {
            cout << "\n--- Frame +1 Translation ---\n" << engine.translateFrame(seq, 1) << "\n";
        } else if (sub == 2) {
            auto frames = engine.translateAllSixFrames(seq);
            cout << "\n--- 6-Frame Translation ---\n";
            for (const auto &ft : frames) {
                printSequencePreview("Frame " + frameLabel(ft.frame), ft.protein, 160);
            }
        } else if (sub == 3) {
            cout << "\nSelect Genetic Code Table:\n";
            cout << "1. Standard (NCBI Table 1)\n";
            cout << "2. Vertebrate Mitochondrial (NCBI Table 2)\n";
            cout << "3. Bacterial & Archaeal (NCBI Table 11)\n";
            int t = readInt("Choice (1-3): ");
            if (t == 2) engine.setGeneticCode(GeneticCodeTable::VertebrateMitochondrial);
            else if (t == 3) engine.setGeneticCode(GeneticCodeTable::BacterialArchaeal);
            else engine.setGeneticCode(GeneticCodeTable::Standard);
            cout << "Switched to: " << geneticCodeName(engine.getGeneticCode()) << "\n";
        } else {
            cout << "Invalid sub-option.\n";
        }
    }

    void handleChoice5_ORFs() {
        const auto &seq = activeSeq().sequence;
        cout << "\n=== 5. Start/Stop Codons & ORF Finder ===\n";
        cout << "1. Frame-aware Start (ATG) & Stop codon positions\n";
        cout << "2. Find all Open Reading Frames across 6 frames (current min: " << minORFaa << " aa)\n";
        int sub = readInt("Select sub-option (1-2): ");

        if (sub == 1) {
            auto hits = ORFDetector::findStartStopCodons(seq, engine);
            int starts = 0, stops = 0;
            cout << "\n--- Start & Stop Codons (Forward Strand) ---\n";
            for (const auto &h : hits) {
                if (h.isStart) starts++; else stops++;
                if (starts + stops <= 40) {
                    cout << (h.isStart ? "[START] " : "[STOP ] ") << h.codon
                         << " at position " << h.position << " (Frame +" << h.frame << ")\n";
                }
            }
            cout << "Total Start (ATG): " << starts << " | Total Stop: " << stops << "\n";
        } else if (sub == 2) {
            int customMin = readInt("Minimum ORF length in amino acids (e.g. 10 or 30): ");
            if (customMin >= 1) minORFaa = customMin;
            auto orfs = ORFDetector::findAllORFs(seq, engine, minORFaa);
            cout << "\n--- Detected ORFs (min " << minORFaa << " aa, " << geneticCodeName(engine.getGeneticCode()) << ") ---\n";
            if (orfs.empty()) {
                cout << "No complete in-frame ORFs found >= " << minORFaa << " aa.\n";
            } else {
                cout << "Found " << orfs.size() << " ORF(s). Longest ORF highlighted first:\n\n";
                for (size_t i = 0; i < orfs.size() && i < 15; i++) {
                    const auto &o = orfs[i];
                    cout << "#" << (i + 1) << " [Frame " << frameLabel(o.frame) << "] "
                         << o.startPos << ".." << o.endPos << " (" << o.lengthBP << " bp / "
                         << o.lengthAA << " aa)\n   Protein: "
                         << (o.protein.size() > 75 ? (o.protein.substr(0, 75) + "...") : o.protein) << "\n";
                }
            }
        } else {
            cout << "Invalid sub-option.\n";
        }
    }

    void handleChoice6_MolecularScans() {
        const auto &seq = activeSeq().sequence;
        cout << "\n=== 6. Molecular Biology Scans ===\n";
        cout << "1. In Silico Restriction Enzyme Digestion (18 enzymes)\n";
        cout << "2. Regulatory Element Presets & Custom IUPAC Motif Search\n";
        cout << "3. CpG Island Detector\n";
        int sub = readInt("Select sub-option (1-3): ");

        if (sub == 1) {
            auto hits = MolecularScanner::digestRestrictionSites(seq);
            cout << "\n--- Restriction Enzyme Digest ---\n";
            if (hits.empty()) {
                cout << "No restriction cut sites found among the 18 standard enzymes.\n";
            } else {
                for (const auto &r : hits) {
                    cout << left << setw(9) << r.enzymeName << " (" << r.site << ", " << r.overhang << ") -> Cuts: ";
                    for (size_t i = 0; i < r.cutPositions.size(); i++) cout << (i ? ", " : "") << r.cutPositions[i];
                    cout << " | Fragments (bp): ";
                    for (size_t i = 0; i < r.fragmentSizes.size(); i++) cout << (i ? ", " : "") << r.fragmentSizes[i];
                    cout << "\n";
                }
            }
        } else if (sub == 2) {
            auto presets = MolecularScanner::scanPresetMotifs(seq);
            cout << "\n--- Preset Regulatory Motifs (Both Strands) ---\n";
            if (presets.empty()) {
                cout << "No preset regulatory elements found.\n";
            } else {
                for (size_t i = 0; i < presets.size() && i < 30; i++) {
                    const auto &m = presets[i];
                    cout << left << setw(19) << m.motifName << " (" << m.pattern << ") strand "
                         << m.strand << " at pos " << m.position << " [" << m.matchedSeq << "]\n";
                }
            }
            string custom = readLine("\nEnter a custom IUPAC motif to search (or press ENTER to skip): ");
            if (!custom.empty()) {
                auto found = MolecularScanner::searchMotif(seq, custom, "Custom");
                cout << "Matches for '" << custom << "': " << found.size() << "\n";
                for (size_t i = 0; i < found.size() && i < 30; i++) {
                    cout << "  Strand " << found[i].strand << " at pos " << found[i].position
                         << " [" << found[i].matchedSeq << "]\n";
                }
            }
        } else if (sub == 3) {
            auto islands = MolecularScanner::detectCpGIslands(seq);
            cout << "\n--- CpG Island Detection (Window 200 bp, GC>=50%, Obs/Exp>=0.60) ---\n";
            if (static_cast<int>(seq.length()) < 200) {
                cout << "Sequence is shorter than 200 bp (minimum CpG island window).\n";
            } else if (islands.empty()) {
                cout << "No CpG islands detected.\n";
            } else {
                for (const auto &cpg : islands) {
                    cout << "Island: " << cpg.startPos << ".." << cpg.endPos << " (" << cpg.length << " bp) | "
                         << "GC = " << formatDouble(cpg.gcPercent) << "% | Obs/Exp = "
                         << formatDouble(cpg.obsExpRatio, 3) << "\n";
                }
            }
        } else {
            cout << "Invalid sub-option.\n";
        }
    }

    void handleChoice7_ProteinProperties() {
        const auto &seq = activeSeq().sequence;
        auto orfs = ORFDetector::findAllORFs(seq, engine, minORFaa);
        ProteinStats ps;
        if (!orfs.empty()) {
            ps = ProteinAnalyzer::analyze(orfs[0].protein, "Longest ORF (Frame " + frameLabel(orfs[0].frame) + ")");
        } else {
            ps = ProteinAnalyzer::analyze(engine.translateFrame(seq, 1), "Frame +1 Translation");
        }

        cout << "\n=== 7. Translated Protein Physicochemical Properties ===\n";
        cout << "Source            : " << ps.sourceLabel << "\n";
        cout << "Length            : " << ps.length << " amino acids\n";
        cout << fixed << setprecision(2);
        cout << "Molecular Weight  : " << ps.molecularWeightKDa << " kDa (" << ps.molecularWeightDa << " Da)\n";
        cout << "Estimated pI      : " << ps.isoelectricPoint << "\n";
        cout << "Net Charge (pH7.4): " << ps.netChargeAt74 << "\n";
        cout << "GRAVY Score       : " << setprecision(3) << ps.gravyScore
             << (ps.gravyScore >= 0 ? " (Hydrophobic)" : " (Hydrophilic)") << "\n";
        cout << "Residue Classes   : Non-polar=" << ps.nonPolarCount
             << ", Polar=" << ps.polarCount
             << ", Basic(+)=" << ps.positiveCount
             << ", Acidic(-)=" << ps.negativeCount << "\n";
    }

    void handleChoice8_FullSuite() {
        auto rep = AnalysisPipeline::runFullAnalysis(activeSeq(), engine, minORFaa);
        cout << "\n=== 8. Complete Analysis Suite Summary ===\n";
        cout << "Accession       : " << rep.dna.accession << " (" << rep.composition.length << " bp)\n";
        cout << "GC / AT Content : " << formatDouble(rep.composition.gcPercent) << "% / "
             << formatDouble(rep.composition.atPercent) << "%  |  Tm: "
             << formatDouble(rep.composition.tmValue) << " C\n";
        cout << "ORFs Detected   : " << rep.orfs.size();
        if (rep.hasLongestORF) {
            cout << " (Longest: Frame " << frameLabel(rep.longestORF.frame) << ", "
                 << rep.longestORF.lengthAA << " aa)";
        }
        cout << "\n";
        cout << "Protein Profile : " << rep.proteinStats.length << " aa, "
             << formatDouble(rep.proteinStats.molecularWeightKDa) << " kDa, pI "
             << formatDouble(rep.proteinStats.isoelectricPoint) << ", GRAVY "
             << formatDouble(rep.proteinStats.gravyScore, 3) << "\n";
        cout << "Restriction Hits: " << rep.restrictionHits.size() << " enzyme(s) cut this sequence\n";
        cout << "Preset Motifs   : " << rep.presetMotifHits.size() << " hit(s)  |  CpG Islands: "
             << rep.cpgIslands.size() << "\n";
        cout << "\nUse Choice 9 to export the full detailed report as CSV, HTML, or PDF.\n";
    }

    void handleChoice9_ExportReport() {
        auto rep = AnalysisPipeline::runFullAnalysis(activeSeq(), engine, minORFaa);
        cout << "\n=== 9. Generate & Export Local Report ===\n";
        cout << "1. Export as CSV  (.csv)\n";
        cout << "2. Export as HTML (.html - offline visual report with SVG charts)\n";
        cout << "3. Export as PDF  (.pdf  - native multi-page PDF document)\n";
        cout << "4. Export ALL THREE (.csv + .html + .pdf)\n";
        int fmt = readInt("Choose report format (1-4): ");

        string defaultBase = "dna_report_" + activeSeq().accession;
        for (char &ch : defaultBase) {
            if (!isalnum(static_cast<unsigned char>(ch)) && ch != '_' && ch != '-') ch = '_';
        }
        string base = readLine("Output base filename [press ENTER for '" + defaultBase + "']: ");
        if (base.empty()) base = defaultBase;

        if (fmt == 1) {
            bool ok = ReportGenerator::exportCSV(rep, base + ".csv");
            cout << (ok ? ("Saved CSV report: " + base + ".csv\n") : "Failed to save CSV.\n");
            if (ok) reportExported = true;
        } else if (fmt == 2) {
            bool ok = ReportGenerator::exportHTML(rep, base + ".html");
            cout << (ok ? ("Saved HTML report: " + base + ".html\n") : "Failed to save HTML.\n");
            if (ok) reportExported = true;
        } else if (fmt == 3) {
            bool ok = ReportGenerator::exportPDF(rep, base + ".pdf");
            cout << (ok ? ("Saved PDF report: " + base + ".pdf\n") : "Failed to save PDF.\n");
            if (ok) reportExported = true;
        } else if (fmt == 4) {
            ReportGenerator::exportAll(rep, base);
            reportExported = true;
        } else {
            cout << "Invalid format choice.\n";
        }
    }

public:
    int runCLI(int argc, char *argv[]) {
        string inputFile;
        string reportFormat = "all";
        string outputBase = "dna_report";
        bool batchAll = false;

        for (int i = 1; i < argc; i++) {
            string arg = argv[i];
            if (arg == "--help" || arg == "-h") {
                cout << "Usage: " << argv[0] << " [fasta_file] [--report csv|html|pdf|all] [--out base_name] [--table 1|2|11] [--min-orf N]\n";
                cout << "Run with no arguments to launch the interactive menu.\n";
                return 0;
            } else if (arg == "--report" && i + 1 < argc) {
                reportFormat = argv[++i];
                batchAll = true;
            } else if (arg == "--out" && i + 1 < argc) {
                outputBase = argv[++i];
            } else if (arg == "--table" && i + 1 < argc) {
                int t = stoi(argv[++i]);
                if (t == 2) engine.setGeneticCode(GeneticCodeTable::VertebrateMitochondrial);
                else if (t == 11) engine.setGeneticCode(GeneticCodeTable::BacterialArchaeal);
                else engine.setGeneticCode(GeneticCodeTable::Standard);
            } else if (arg == "--min-orf" && i + 1 < argc) {
                minORFaa = max(1, stoi(argv[++i]));
            } else if (arg == "--all") {
                batchAll = true;
            } else if (arg[0] != '-') {
                inputFile = arg;
            }
        }

        if (inputFile.empty()) {
            return runInteractive();
        }

        auto loaded = FastaParser::loadFromFile(inputFile);
        if (loaded.empty()) {
            cerr << "Error: Could not load valid FASTA sequence from " << inputFile << "\n";
            return 1;
        }

        for (size_t idx = 0; idx < loaded.size(); idx++) {
            const auto &seq = loaded[idx];
            if (!seq.isValid()) continue;
            auto rep = AnalysisPipeline::runFullAnalysis(seq, engine, minORFaa);
            string base = (loaded.size() == 1) ? outputBase : (outputBase + "_" + to_string(idx + 1));

            cout << "Analyzed " << seq.accession << " (" << rep.composition.length
                 << " bp, GC=" << formatDouble(rep.composition.gcPercent)
                 << "%, ORFs=" << rep.orfs.size() << ")\n";

            if (batchAll) {
                if (reportFormat == "csv") {
                    ReportGenerator::exportCSV(rep, base + ".csv");
                    cout << "  -> Saved " << base << ".csv\n";
                } else if (reportFormat == "html") {
                    ReportGenerator::exportHTML(rep, base + ".html");
                    cout << "  -> Saved " << base << ".html\n";
                } else if (reportFormat == "pdf") {
                    ReportGenerator::exportPDF(rep, base + ".pdf");
                    cout << "  -> Saved " << base << ".pdf\n";
                } else {
                    ReportGenerator::exportAll(rep, base);
                }
            }
        }
        return 0;
    }

    int runInteractive() {
        cout << "======================================================\n";
        cout << "     CODON TRANSLATOR & DNA SEQUENCE ANALYZER (C++)\n";
        cout << "======================================================\n";

        if (!loadSequencesInteractive()) {
            return 0;
        }

        while (true) {
            cout << "\n======================================================\n";
            cout << "  MAIN MENU  [" << activeSeq().accession << " | " << activeSeq().getLength() << " bp]\n";
            cout << "======================================================\n";
            cout << " 1. Sequence Overview & Composition (Counts, GC%, Skew, Tm)\n";
            cout << " 2. Strand Operations (Complement, RevComp, mRNA, Slice)\n";
            cout << " 3. Codon Display & Codon Usage (RSCU)\n";
            cout << " 4. DNA-to-Protein Translation (Frame +1, 6-Frame, NCBI Code)\n";
            cout << " 5. Start/Stop Codons & Open Reading Frame (ORF) Finder\n";
            cout << " 6. Molecular Biology Scans (Restriction, Motifs, CpG Islands)\n";
            cout << " 7. Translated Protein Physicochemical Properties\n";
            cout << " 8. Run Complete Analysis Suite (All Modules)\n";
            cout << " 9. Generate & Export Local Report (CSV / HTML / PDF)\n";
            cout << "10. Load New FASTA / Exit\n";

            int choice = readInt("\nEnter your choice (1-10): ");

            switch (choice) {
                case 1: handleChoice1_Composition(); break;
                case 2: handleChoice2_Strands(); break;
                case 3: handleChoice3_Codons(); break;
                case 4: handleChoice4_Translation(); break;
                case 5: handleChoice5_ORFs(); break;
                case 6: handleChoice6_MolecularScans(); break;
                case 7: handleChoice7_ProteinProperties(); break;
                case 8: handleChoice8_FullSuite(); break;
                case 9: handleChoice9_ExportReport(); break;
                case 10: {
                    cout << "\n1. Load a new FASTA sequence / file\n";
                    cout << "2. Exit program\n";
                    int sub = readInt("Select option (1-2): ");
                    if (sub == 1) {
                        loadSequencesInteractive();
                    } else {
                        if (!reportExported) {
                            string saveAns = readLine("\nWould you like to export a local report (CSV/HTML/PDF) before exiting? (y/n): ");
                            if (!saveAns.empty() && tolower(static_cast<unsigned char>(saveAns[0])) == 'y') {
                                handleChoice9_ExportReport();
                            }
                        }
                        cout << "\nThank you for using the DNA Sequence Analyzer!\n";
                        return 0;
                    }
                    break;
                }
                default:
                    cout << "\nInvalid choice! Please enter 1-10.\n";
                    break;
            }
        }
    }
};

// ============================================================================
// MAIN ENTRY POINT
// ============================================================================

int main(int argc, char *argv[]) {
    CLIController app;
    return app.runCLI(argc, argv);
}