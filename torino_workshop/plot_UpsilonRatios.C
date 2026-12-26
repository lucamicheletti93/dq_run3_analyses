
#include <TROOT.h>
#include <TCanvas.h>
#include <TGraphAsymmErrors.h>
#include <TLegend.h>
#include <TH1F.h>
#include <TAxis.h>
#include <TStyle.h>
#include <TColor.h>

#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <string>
#include <cmath>
#include <cstdlib>
#include <algorithm>
#include <cctype>

// ============================================================
// Struttura dei punti
// ============================================================

struct UpsilonPoint {
    double x;
    double y;
    double exLow;
    double exHigh;
    double eyLow;
    double eyHigh;
};

// ============================================================
// Funzioni di utilita'
// ============================================================

////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
void LoadStyle() {
    int font = 42;
    gStyle->SetFrameBorderMode(0);
    gStyle->SetFrameFillColor(0);
    gStyle->SetCanvasBorderMode(0);
    gStyle->SetPadBorderMode(0);
    gStyle->SetPadColor(10);
    gStyle->SetCanvasColor(10);
    gStyle->SetTitleFillColor(10);
    gStyle->SetTitleBorderSize(1);
    gStyle->SetStatColor(10);
    gStyle->SetStatBorderSize(1);
    gStyle->SetLegendBorderSize(1);
    gStyle->SetDrawBorder(0);
    gStyle->SetTextFont(font);
    gStyle->SetStatFontSize(0.05);
    gStyle->SetStatX(0.97);
    gStyle->SetStatY(0.98);
    gStyle->SetStatH(0.03);
    gStyle->SetStatW(0.3);
    gStyle->SetPadTickX(1);
    gStyle->SetPadTickY(1);
    gStyle->SetTickLength(0.02,"y");
    gStyle->SetEndErrorSize(3);
    gStyle->SetLabelSize(0.05,"xyz");
    gStyle->SetLabelFont(font,"xyz");
    gStyle->SetLabelOffset(0.01,"xyz");
    gStyle->SetTitleFont(font,"xyz");
    gStyle->SetTitleOffset(0.9,"x");
    gStyle->SetTitleOffset(1.02,"y");
    gStyle->SetTitleSize(0.05,"xyz");
    gStyle->SetMarkerSize(1.3);
    gStyle->SetOptStat(0);
    gStyle->SetEndErrorSize(0);
    gStyle->SetCanvasPreferGL(kTRUE);
    gStyle->SetHatchesSpacing(0.5);
    gStyle->SetPadLeftMargin(0.15);
    gStyle->SetPadBottomMargin(0.15);
    gStyle->SetPadTopMargin(0.05);
    gStyle->SetPadRightMargin(0.05);
    gStyle->SetEndErrorSize(0.0);
    gStyle->SetTitleSize(0.05,"X");
    gStyle->SetTitleSize(0.045,"Y");
    gStyle->SetLabelSize(0.045,"X");
    gStyle->SetLabelSize(0.045,"Y");
    gStyle->SetTitleOffset(1.2,"X");
    gStyle->SetTitleOffset(1.35,"Y");
}

std::vector<std::string> splitCSV(const std::string& line) {

    std::vector<std::string> fields;
    std::stringstream ss(line);
    std::string field;

    while (std::getline(ss, field, ',')) {

        field.erase(
            std::remove(field.begin(), field.end(), '"'),
            field.end()
        );

        size_t first = field.find_first_not_of(" \t\r");
        size_t last  = field.find_last_not_of(" \t\r");

        if (first == std::string::npos)
            field = "";
        else
            field = field.substr(first, last - first + 1);

        fields.push_back(field);
    }

    return fields;
}


bool toDouble(const std::string& s, double& value) {

    if (s.empty()) return false;

    char* end = nullptr;
    value = std::strtod(s.c_str(), &end);

    return end != s.c_str() && *end == '\0';
}


// ============================================================
// LETTURA PP
//
// CSV HEPData:
// Figure2-right.TheratiosY(nS)-Y(1S)asfunctionsofN_track.csv
//
// Si legge esclusivamente il primo blocco: Upsilon(2S)/Upsilon(1S)
// Il secondo blocco, Upsilon(3S)/Upsilon(1S), viene ignorato.
// ============================================================

std::vector<UpsilonPoint> readPP(const char* filename, string state = "2S") {

    std::vector<UpsilonPoint> points;

    std::ifstream file(filename);

    if (!file.is_open()) {
        std::cerr << "ERRORE: impossibile aprire il file pp: "
                  << filename << std::endl;
        return points;
    }

    string stateName1, stateName2;
    if (state == "2S") {
        stateName1 = "2$S";
        stateName2 = "3$S";
    } else if (state == "3S") {
        stateName1 = "3$S";
        stateName2 = "2$S";
    } else {
        std::cerr << "ERRORE: stato sconosciuto: "
                  << state << std::endl;
        return points;
    }

    std::string line;
    bool readingState = false;

    while (std::getline(file, line)) {

        if (line.empty()) continue;
        if (line[0] == '#') continue;

        auto f = splitCSV(line);

        if (f.size() < 8) continue;

        // Riconoscimento delle intestazioni HEPData
        if (line.find("$N_{track}$") != std::string::npos) {

            if (line.find(stateName1) != std::string::npos) {
                readingState = true;
                continue;
            }

            if (line.find(stateName2) != std::string::npos) {
                readingState = false;
                continue;
            }
        }

        if (!readingState) continue;

        UpsilonPoint p;

        double xLow, xHigh;
        double statPlus, statMinus;
        double totalPlus, totalMinus;

        if (!toDouble(f[0], p.x)) continue;
        if (!toDouble(f[1], xLow)) continue;
        if (!toDouble(f[2], xHigh)) continue;
        if (!toDouble(f[3], p.y)) continue;
        if (!toDouble(f[4], statPlus)) continue;
        if (!toDouble(f[5], statMinus)) continue;
        if (!toDouble(f[6], totalPlus)) continue;
        if (!toDouble(f[7], totalMinus)) continue;

        p.exLow  = p.x - xLow;
        p.exHigh = xHigh - p.x;

        // Gli errori total sono gia' comprensivi
        // delle componenti statistiche e sistematiche.
        p.eyHigh = std::abs(totalPlus);
        p.eyLow  = std::abs(totalMinus);

        points.push_back(p);
    }

    std::cout << "pp: letti " << points.size()
              << " punti." << std::endl;

    return points;
}


// ============================================================
// LETTURA OO
//
// CSV HEPData:
// Figure3a2S-1S.csv
//
// Prima tabella: S21 e relativi errori.
// Seconda tabella: molteplicità media e deviazione standard.
//
// Le molteplicità medie sono:
// 50 +/- 14, 94 +/- 13, 179 +/- 32, 328 +/- 68.
// ============================================================

std::vector<UpsilonPoint> readOO(const char* filename) {

    std::vector<UpsilonPoint> points;

    std::ifstream file(filename);

    if (!file.is_open()) {
        std::cerr << "ERRORE: impossibile aprire il file OO: "
                  << filename << std::endl;
        return points;
    }

    const double meanNtrk[4] = {
        50., 94., 179., 328.
    };

    const double sigmaNtrk[4] = {
        14., 13., 32., 68.
    };

    std::string line;
    int index = 0;

    while (std::getline(file, line)) {

        if (line.empty()) continue;
        if (line[0] == '#') continue;

        // Le righe dei dati iniziano con un intervallo:
        // [0-68], [68-114], ecc.
        if (line[0] != '[') continue;

        auto f = splitCSV(line);

        if (f.size() < 6) continue;
        if (index >= 4) break;

        UpsilonPoint p;

        double statPlus, statMinus;
        double systPlus, systMinus;

        if (!toDouble(f[1], p.y)) continue;
        if (!toDouble(f[2], statPlus)) continue;
        if (!toDouble(f[3], statMinus)) continue;
        if (!toDouble(f[4], systPlus)) continue;
        if (!toDouble(f[5], systMinus)) continue;

        p.x = meanNtrk[index];

        // La deviazione standard e' usata come estensione
        // orizzontale della distribuzione di molteplicità.
        p.exLow  = sigmaNtrk[index];
        p.exHigh = sigmaNtrk[index];

        p.eyHigh = std::sqrt(
            statPlus * statPlus +
            systPlus * systPlus
        );

        p.eyLow = std::sqrt(
            statMinus * statMinus +
            systMinus * systMinus
        );

        points.push_back(p);
        index++;
    }

    std::cout << "OO: letti " << points.size()
              << " punti." << std::endl;

    return points;
}


// ============================================================
// LETTURA PbPb
//
// CSV normalizzato:
// Figure3a2S-1S_PbPb.csv
//
// Colonne:
// Ntrk_corr,Y_2S_over_1S,stat_plus,stat_minus,
// syst_plus,syst_minus
// ============================================================

std::vector<UpsilonPoint> readPbPb(const char* filename) {

    std::vector<UpsilonPoint> points;

    std::ifstream file(filename);

    if (!file.is_open()) {
        std::cerr << "ERRORE: impossibile aprire il file PbPb: "
                  << filename << std::endl;
        return points;
    }

    std::string line;

    while (std::getline(file, line)) {

        if (line.empty()) continue;
        if (line[0] == '#') continue;

        auto f = splitCSV(line);

        if (f.size() < 6) continue;

        UpsilonPoint p;

        double statPlus, statMinus;
        double systPlus, systMinus;

        if (!toDouble(f[0], p.x)) continue;
        if (!toDouble(f[1], p.y)) continue;
        if (!toDouble(f[2], statPlus)) continue;
        if (!toDouble(f[3], statMinus)) continue;
        if (!toDouble(f[4], systPlus)) continue;
        if (!toDouble(f[5], systMinus)) continue;

        p.exLow = 0.;
        p.exHigh = 0.;

        p.eyHigh = std::sqrt(
            statPlus * statPlus +
            systPlus * systPlus
        );

        p.eyLow = std::sqrt(
            statMinus * statMinus +
            systMinus * systMinus
        );

        points.push_back(p);
    }

    std::cout << "PbPb: letti " << points.size()
              << " punti." << std::endl;

    return points;
}


// ============================================================
// CREAZIONE GRAFICO
// ============================================================

TGraphAsymmErrors* makeGraph(
    const std::vector<UpsilonPoint>& points,
    int color,
    int markerStyle,
    double markerSize
) {

    TGraphAsymmErrors* graph =
        new TGraphAsymmErrors(points.size());

    for (int i = 0; i < (int)points.size(); i++) {

        const UpsilonPoint& p = points[i];

        graph->SetPoint(i, p.x, p.y);

        graph->SetPointError(
            i,
            p.exLow,
            p.exHigh,
            p.eyLow,
            p.eyHigh
        );
    }

    graph->SetMarkerColor(color);
    graph->SetLineColor(color);
    graph->SetMarkerStyle(markerStyle);
    graph->SetMarkerSize(markerSize);
    graph->SetLineWidth(2);

    return graph;
}


// ============================================================
// FUNZIONE PRINCIPALE
// ============================================================

void plot_UpsilonRatios() {
    LoadStyle();
    gStyle->SetOptStat(0);

    // --------------------------------------------------------
    // Lettura file root
    // --------------------------------------------------------
    TFile *fInPythia = TFile::Open("UpsilonratiosVsntrack.root");
    TMultiGraph *h2S1SPythiaShowerOff = (TMultiGraph*)fInPythia->Get("upsilon2s_over_1s_vs_ntrk_showers_off_curve_band");
    TMultiGraph *h3S1SPythiaShowerOff = (TMultiGraph*)fInPythia->Get("upsilon3s_over_1s_vs_ntrk_showers_off_curve_band");
    TMultiGraph *h2S1SPythiaShowerOn = (TMultiGraph*)fInPythia->Get("upsilon2s_over_1s_vs_ntrk_showers_on_curve_band");
    TMultiGraph *h3S1SPythiaShowerOn = (TMultiGraph*)fInPythia->Get("upsilon3s_over_1s_vs_ntrk_showers_on_curve_band");

    // --------------------------------------------------------
    // Lettura dei tre CSV
    // --------------------------------------------------------

    auto data2S1SPP = readPP("Figure2-right.TheratiosY(nS)-Y(1S)asfunctionsofN_track.csv", "2S");
    auto data3S1SPP = readPP("Figure2-right.TheratiosY(nS)-Y(1S)asfunctionsofN_track.csv", "3S");

    auto data2S1SOO = readOO("Figure3a2S-1S.csv");
    auto data3S1SOO = readOO("Figure3a3S-1S.csv");

    auto data2S1SPbPb = readPbPb("Figure3a2S-1S_PbPb.csv");
    auto data3S1SPbPb = readPbPb("Figure3a3S-1S_PbPb.csv");

    // Controllo dei dati
    if (data2S1SPP.empty() || data3S1SPP.empty() || data2S1SOO.empty() || data3S1SOO.empty() || data2S1SPbPb.empty() || data3S1SPbPb.empty()) {

        std::cerr << "\nERRORE: uno o più dataset sono vuoti."
                  << "\nControlla i nomi dei file e la cartella di lavoro."
                  << std::endl;

        return;
    }

    // --------------------------------------------------------
    // Creazione dei grafici
    // --------------------------------------------------------

    TGraphAsymmErrors* gra2S1SPP = makeGraph(data2S1SPP, kRed+1, 20, 1);
    TGraphAsymmErrors* gra3S1SPP = makeGraph(data3S1SPP, kAzure+4, 20, 1);

    TF1 *func2S1SPP = new TF1("func2S1SPP", "exp([0]+[1]*x) + [2]", 0, 120);
    func2S1SPP->SetLineColor(kRed+1);
    gra2S1SPP->Fit(func2S1SPP, "R0");
    TF1 *funcExt2S1SPP = new TF1("funcExt2S1SPP", "exp([0]+[1]*x) + [2]", 120, 1e4);
    funcExt2S1SPP->SetLineColor(kRed+1);
    for (int i = 0;i < 3;i++) {funcExt2S1SPP->FixParameter(i, func2S1SPP->GetParameter(i));}
    funcExt2S1SPP->SetLineStyle(kDashed);
    funcExt2S1SPP->SetNpx(1000);

    TF1 *func3S1SPP = new TF1("func3S1SPP", "exp([0]+[1]*x) + [2]", 0, 120);
    func3S1SPP->SetLineColor(kAzure+4);
    gra3S1SPP->Fit(func3S1SPP, "R0");
    TF1 *funcExt3S1SPP = new TF1("funcExt3S1SPP", "exp([0]+[1]*x) + [2]", 120, 1e4);
    funcExt3S1SPP->SetLineColor(kAzure+4);
    for (int i = 0;i < 3;i++) {funcExt3S1SPP->FixParameter(i, func3S1SPP->GetParameter(i));}
    funcExt3S1SPP->SetLineStyle(kDashed);
    funcExt3S1SPP->SetNpx(1000);

    TGraphAsymmErrors* gra2S1SOO = makeGraph(data2S1SOO, kRed+1, 33, 2);
    TGraphAsymmErrors* gra3S1SOO = makeGraph(data3S1SOO, kAzure+4, 33, 2);

    TGraphAsymmErrors* gra2S1SPbPb = makeGraph(data2S1SPbPb, kRed+1, 21, 1);
    TGraphAsymmErrors* gra3S1SPbPb = makeGraph(data3S1SPbPb, kAzure+4, 21, 1);

    // --------------------------------------------------------
    // Canvas
    // --------------------------------------------------------

    TCanvas* canvas = new TCanvas("canvas", "Upsilon 2S over 1S", 800, 600);
    gPad->SetLogx(true);

    canvas->SetLeftMargin(0.13);
    canvas->SetRightMargin(0.05);
    canvas->SetBottomMargin(0.13);
    canvas->SetTopMargin(0.06);

    canvas->SetTicks(1, 1);

    // --------------------------------------------------------
    // Assi
    // --------------------------------------------------------

    TH1F* frame = canvas->DrawFrame(1, 0, 10000., 0.50);

    frame->GetXaxis()->SetTitle(
        "Track multiplicity"
    );

    frame->GetYaxis()->SetTitle("#varUpsilon(nS) / #varUpsilon(1S)");

    frame->GetXaxis()->SetTitleSize(0.045);
    frame->GetYaxis()->SetTitleSize(0.045);

    frame->GetXaxis()->SetLabelSize(0.040);
    frame->GetYaxis()->SetLabelSize(0.040);

    frame->GetXaxis()->SetTitleOffset(1.15);
    frame->GetYaxis()->SetTitleOffset(1.25);

    // --------------------------------------------------------
    // Disegno dei tre sistemi
    // --------------------------------------------------------

    h2S1SPythiaShowerOff->Draw("E2");
    h3S1SPythiaShowerOff->Draw("E2");
    h2S1SPythiaShowerOn->Draw("E2");
    h3S1SPythiaShowerOn->Draw("E2");
    gra2S1SPP->Draw("P SAME");
    gra3S1SPP->Draw("P SAME");
    func2S1SPP->Draw("SAME");
    funcExt2S1SPP->Draw("SAME");
    func3S1SPP->Draw("SAME");
    funcExt3S1SPP->Draw("SAME");
    gra2S1SOO->Draw("P SAME");
    gra3S1SOO->Draw("P SAME");
    gra2S1SPbPb->Draw("P SAME");
    gra3S1SPbPb->Draw("P SAME");
    // --------------------------------------------------------
    // Legenda
    // --------------------------------------------------------

    TLatex *latexTitle = new TLatex();
    latexTitle->SetTextSize(0.035);
    latexTitle->SetNDC();
    latexTitle->SetTextFont(42);
    latexTitle->DrawLatex(0.61, 0.82, "#frac{#varUpsilon(2S)}{#varUpsilon(1S)}");
    latexTitle->DrawLatex(0.68, 0.82, "#frac{#varUpsilon(3S)}{#varUpsilon(1S)}");

    TLegend* legend1 = new TLegend(0.63, 0.63,0.68, 0.78);
    legend1->SetBorderSize(0);
    legend1->SetFillStyle(0);
    legend1->SetTextSize(0.040);
    legend1->AddEntry(gra2S1SPP, " ", "p");
    legend1->AddEntry(gra2S1SOO, " ", "p");
    legend1->AddEntry(gra2S1SPbPb, " ", "p");
    legend1->Draw();

    TLegend* legend2 = new TLegend(0.68, 0.63,0.88, 0.78);
    legend2->SetBorderSize(0);
    legend2->SetFillStyle(0);
    legend2->SetTextSize(0.040);
    legend2->AddEntry(gra3S1SPP, "pp", "p");
    legend2->AddEntry(gra3S1SOO, "OO", "p");
    legend2->AddEntry(gra3S1SPbPb, "Pb#minusPb", "p");
    legend2->Draw();

    // --------------------------------------------------------
    // Salvataggio
    // --------------------------------------------------------

    canvas->RedrawAxis();
    canvas->SaveAs("Upsilon_2S_over_1S_pp_OO_PbPb.png");
    canvas->SaveAs("Upsilon_2S_over_1S_pp_OO_PbPb.pdf");
    std::cout << "\nGrafico salvato correttamente." << std::endl;
}
