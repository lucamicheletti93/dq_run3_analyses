void LoadStyle();
void SetLegend(TLegend *);
void SetGraph(TGraphErrors *, Color_t , double , int , double , bool );
void SetAsymmGraph(TGraphAsymmErrors *, Color_t , double , int , double , bool );
TGraphAsymmErrors* DoGraphFromTHU(string);
std::vector<TGraphErrors*> DoGraphFromTAMU(string);

void paper_results() {
    LoadStyle();
    // ***************************************************************************************** //
    // Theory predictions from THU
    // ***************************************************************************************** //
    gStyle->SetHatchesSpacing(1.0);
    
    string fInNameTHUFwdCentr020 = "jpsi_raa_thu_fwd_0_100.dat";
    TGraphAsymmErrors *graTHUFwdCentr0100CentrVal = DoGraphFromTHU(fInNameTHUFwdCentr020);
    graTHUFwdCentr0100CentrVal->SetLineColorAlpha(kAzure+4,0.5);
    graTHUFwdCentr0100CentrVal->SetFillStyle(3357);
    graTHUFwdCentr0100CentrVal->SetFillColorAlpha(kAzure+4,0.5);

    string fInNameTHUMidCentr020 = "jpsi_raa_thu_mid_0_100.dat";
    TGraphAsymmErrors *graTHUMidCentr0100CentrVal = DoGraphFromTHU(fInNameTHUMidCentr020);
    graTHUMidCentr0100CentrVal->SetLineColorAlpha(kAzure+4,0.5);
    graTHUMidCentr0100CentrVal->SetFillStyle(3357);
    graTHUMidCentr0100CentrVal->SetFillColorAlpha(kAzure+4,0.5);


    // ***************************************************************************************** //
    // Theory predictions from TAMU
    // ***************************************************************************************** //
    string fInNameTAMUFwdCentr0100 = "jpsi_raa_tamu_fwd_0_100.dat";
    std::vector<TGraphErrors*> graTAMUFwdCentr0100s = DoGraphFromTAMU(fInNameTAMUFwdCentr0100);

    TGraphErrors *graTAMUFwdCentr0100Total = new TGraphErrors(*graTAMUFwdCentr0100s[3]);
    graTAMUFwdCentr0100Total->SetFillColorAlpha(kOrange+7,0.5);
    graTAMUFwdCentr0100Total->SetLineColorAlpha(kOrange+7,0.5);

    string fInNameTAMUMidCentr0100 = "jpsi_raa_tamu_mid_0_100.dat";
    std::vector<TGraphErrors*> graTAMUMidCentr0100s = DoGraphFromTAMU(fInNameTAMUMidCentr0100);

    TGraphErrors *graTAMUMidCentr0100Total = new TGraphErrors(*graTAMUMidCentr0100s[3]);
    graTAMUMidCentr0100Total->SetFillColorAlpha(kOrange+7,0.5);
    graTAMUMidCentr0100Total->SetLineColorAlpha(kOrange+7,0.5);





    double ptJpsiMidCentrBinsPbPbCentr010[] = {0.575, 1.5, 2.5, 3.5, 4.5, 6.0, 8.5, 12.5};
    double ptJpsiMidWidthBinsPbPbCentr010[] = {0.425, 0.5, 0.5, 0.5, 0.5, 1.0, 1.5, 2.5};
    double ptJpsiMidSystBinsPbPbCentr010[] = {0.25, 0.25, 0.25, 0.25, 0.25, 0.25, 0.25, 0.25};

    double rPbPbJpsiMidCentr010Vals[] = {1.0752, 1.1504, 1.0901, 0.75131, 0.5041, 0.3136, 0.24229, 0.34003};
    double rPbPbJpsiMidCentr010Stats[] = {0.1697, 0.12632, 0.12865, 0.097259, 0.072678, 0.045501, 0.04884, 0.071668};
    double rPbPbJpsiMidCentr010Systs[] = {0.13201, 0.15317, 0.13917, 0.094794, 0.067037, 0.03817, 0.030227, 0.061882};

    TGraphErrors *graStatRPbPbJpsiMidCentr010 = new TGraphErrors(8, ptJpsiMidCentrBinsPbPbCentr010, rPbPbJpsiMidCentr010Vals, ptJpsiMidWidthBinsPbPbCentr010, rPbPbJpsiMidCentr010Stats);
    SetGraph(graStatRPbPbJpsiMidCentr010, kRed+1, 2, 20, 0.5, false);
    
    TGraphErrors *graSystRPbPbJpsiMidCentr010 = new TGraphErrors(8, ptJpsiMidCentrBinsPbPbCentr010, rPbPbJpsiMidCentr010Vals, ptJpsiMidSystBinsPbPbCentr010, rPbPbJpsiMidCentr010Systs);
    SetGraph(graSystRPbPbJpsiMidCentr010, kRed+1, 2, 20, 0.5, true);


    double ptJpsiMidCentrBinsPbPbCentr3050[] = {0.825, 2.25, 3.75, 5.75, 8.5, 12.5};
    double ptJpsiMidWidthBinsPbPbCentr3050[] = {0.675, 0.75, 0.75, 1.25, 1.5, 2.5};
    double ptJpsiMidSystBinsPbPbCentr3050[] = {0.25, 0.25, 0.25, 0.25, 0.25, 0.25};

    double rPbPbJpsiMidCentr3050Vals[] = {0.7336, 0.75842, 0.70628, 0.5565, 0.39802, 0.7063};
    double rPbPbJpsiMidCentr3050Stats[] = {0.10486, 0.0901, 0.078014, 0.06683, 0.078292, 0.10942};
    double rPbPbJpsiMidCentr3050Systs[] = {0.07312, 0.078125, 0.067958, 0.059722, 0.037823, 0.14054};

    TGraphErrors *graStatRPbPbJpsiMidCentr3050 = new TGraphErrors(6, ptJpsiMidCentrBinsPbPbCentr3050, rPbPbJpsiMidCentr3050Vals, ptJpsiMidWidthBinsPbPbCentr3050, rPbPbJpsiMidCentr3050Stats);
    SetGraph(graStatRPbPbJpsiMidCentr3050, kAzure+4, 2, 20, 0.5, false);
    
    TGraphErrors *graSystRPbPbJpsiMidCentr3050 = new TGraphErrors(6, ptJpsiMidCentrBinsPbPbCentr3050, rPbPbJpsiMidCentr3050Vals, ptJpsiMidSystBinsPbPbCentr3050, rPbPbJpsiMidCentr3050Systs);
    SetGraph(graSystRPbPbJpsiMidCentr3050, kAzure+4, 2, 20, 0.5, true);
    







    const int nPtBinsFwdPbPb = 14;
    double ptJpsiFwdCentrBinsPbPb[nPtBinsFwdPbPb] = {0.65, 1.5, 2.5, 3.5, 4.5, 5.5, 6.5, 7.5, 8.5, 9.5, 10.5, 11.5, 13.5, 17.5};
    double ptJpsiFwdWidthBinsPbPb[nPtBinsFwdPbPb] = {0.35, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 1.5, 2.5};
    double ptJpsiFwdSystBinsPbPb[nPtBinsFwdPbPb] = {0.25, 0.25, 0.25, 0.25, 0.25, 0.25, 0.25, 0.25, 0.25, 0.25, 0.25, 0.25, 0.25, 0.25};

    double rPbPbJpsiFwdCentr020Vals[nPtBinsFwdPbPb] = {0.699, 0.673, 0.630, 0.498, 0.392, 0.333, 0.276, 0.276, 0.259, 0.239, 0.263, 0.256, 0.266, 0.315};
    double rPbPbJpsiFwdCentr020Stats[nPtBinsFwdPbPb] = {0.0173, 0.0107, 0.00994, 0.0109, 0.00995, 0.00959, 0.00978, 0.013, 0.0152, 0.0185, 0.0245, 0.0326, 0.0269, 0.055};
    double rPbPbJpsiFwdCentr020Systs[nPtBinsFwdPbPb] = {0.0512, 0.0434, 0.0434, 0.0333, 0.0271, 0.0214, 0.0171, 0.0182, 0.016, 0.0163, 0.0162, 0.0187, 0.0186, 0.027};

    TGraphErrors *graStatRPbPbJpsiFwdCentr020 = new TGraphErrors(10, ptJpsiFwdCentrBinsPbPb, rPbPbJpsiFwdCentr020Vals, ptJpsiFwdWidthBinsPbPb, rPbPbJpsiFwdCentr020Stats);
    SetGraph(graStatRPbPbJpsiFwdCentr020, kRed+1, 2, 20, 0.5, false);
    
    TGraphErrors *graSystRPbPbJpsiFwdCentr020 = new TGraphErrors(10, ptJpsiFwdCentrBinsPbPb, rPbPbJpsiFwdCentr020Vals, ptJpsiFwdSystBinsPbPb, rPbPbJpsiFwdCentr020Systs);
    SetGraph(graSystRPbPbJpsiFwdCentr020, kRed+1, 2, 20, 0.5, true);



    double rPbPbJpsiFwdCentr2040Vals[nPtBinsFwdPbPb] = {0.676, 0.648, 0.631, 0.539, 0.475, 0.423, 0.411, 0.405, 0.386, 0.352, 0.384, 0.442, 0.340, 0.529};
    double rPbPbJpsiFwdCentr2040Stats[nPtBinsFwdPbPb] = {0.0193, 0.0135, 0.0138, 0.0109, 0.011, 0.0121, 0.0145, 0.0188, 0.0228, 0.0279, 0.037, 0.0578, 0.0371, 0.0929};
    double rPbPbJpsiFwdCentr2040Systs[nPtBinsFwdPbPb] = {0.0468, 0.0421, 0.0391, 0.0337, 0.0289, 0.024, 0.0229, 0.0237, 0.0225, 0.0194, 0.0204, 0.0306, 0.0237, 0.0302};

    TGraphErrors *graStatRPbPbJpsiFwdCentr2040 = new TGraphErrors(10, ptJpsiFwdCentrBinsPbPb, rPbPbJpsiFwdCentr2040Vals, ptJpsiFwdWidthBinsPbPb, rPbPbJpsiFwdCentr2040Stats);
    SetGraph(graStatRPbPbJpsiFwdCentr2040, kGreen+2, 2, 20, 0.5, false);
    
    TGraphErrors *graSystRPbPbJpsiFwdCentr2040 = new TGraphErrors(10, ptJpsiFwdCentrBinsPbPb, rPbPbJpsiFwdCentr2040Vals, ptJpsiFwdSystBinsPbPb, rPbPbJpsiFwdCentr2040Systs);
    SetGraph(graSystRPbPbJpsiFwdCentr2040, kGreen+2, 2, 20, 0.5, true);



    double rPbPbJpsiFwdCentr4090Vals[nPtBinsFwdPbPb] = {0.684, 0.677, 0.662, 0.661, 0.625, 0.618, 0.605, 0.592, 0.622, 0.540, 0.566, 0.570, 0.689, 0.706};
    double rPbPbJpsiFwdCentr4090Stats[nPtBinsFwdPbPb] = {0.0205, 0.0131, 0.0128, 0.0131, 0.0144, 0.0176, 0.0214, 0.0277, 0.0369, 0.0429, 0.0553, 0.0757, 0.0709, 0.135};
    double rPbPbJpsiFwdCentr4090Systs[nPtBinsFwdPbPb] = {0.0486, 0.0442, 0.0415, 0.0432, 0.0385, 0.0352, 0.0335, 0.0352, 0.0376, 0.0289, 0.0441, 0.0389, 0.0666, 0.0832};

    TGraphErrors *graStatRPbPbJpsiFwdCentr4090 = new TGraphErrors(10, ptJpsiFwdCentrBinsPbPb, rPbPbJpsiFwdCentr4090Vals, ptJpsiFwdWidthBinsPbPb, rPbPbJpsiFwdCentr4090Stats);
    SetGraph(graStatRPbPbJpsiFwdCentr4090, kAzure+4, 2, 20, 0.5, false);
    
    TGraphErrors *graSystRPbPbJpsiFwdCentr4090 = new TGraphErrors(10, ptJpsiFwdCentrBinsPbPb, rPbPbJpsiFwdCentr4090Vals, ptJpsiFwdSystBinsPbPb, rPbPbJpsiFwdCentr4090Systs);
    SetGraph(graSystRPbPbJpsiFwdCentr4090, kAzure+4, 2, 20, 0.5, true);



    double ptJpsiFwdCentrBinsOO[] = {0.50, 1.50, 2.50, 3.50, 4.50, 5.50, 7.00};
    double ptJpsiFwdWidthBinsOO[] = {0.50, 0.50, 0.50, 0.50, 0.50, 0.50, 0.50};
    double ptJpsiFwdSystBinsOO[] = {0.25, 0.25, 0.25, 0.25, 0.25, 0.25, 0.25};

    double rOOJpsiFwdCentr0100Vals[] = {0.58, 0.63, 0.63, 0.65, 0.68, 0.67, 0.64};
    double rOOJpsiFwdCentr0100Stats[] = {0.01, 0.01, 0.01, 0.01, 0.02, 0.02, 0.02};
    double rOOJpsiFwdCentr0100Systs[] = {0.04, 0.05, 0.04, 0.04, 0.05, 0.05, 0.05};

    TGraphErrors *graStatROOJpsiFwdCentr0100 = new TGraphErrors(7, ptJpsiFwdCentrBinsOO, rOOJpsiFwdCentr0100Vals, ptJpsiFwdWidthBinsOO, rOOJpsiFwdCentr0100Stats);
    SetGraph(graStatROOJpsiFwdCentr0100, kBlack, 2, 20, 1, false);
    
    TGraphErrors *graSystROOJpsiFwdCentr0100 = new TGraphErrors(7, ptJpsiFwdCentrBinsOO, rOOJpsiFwdCentr0100Vals, ptJpsiFwdSystBinsOO, rOOJpsiFwdCentr0100Systs);
    SetGraph(graSystROOJpsiFwdCentr0100, kBlack, 2, 20, 1, true);


    double ptJpsiMidCentrBinsOO[] = {0.5, 1.5, 2.5, 3.5, 4.5, 6.0, 8.5};
    double ptJpsiMidWidthBinsOO[] = {0.5, 0.5, 0.5, 0.5, 0.5, 1.0, 1.5};
    double ptJpsiMidSystBinsOO[] = {0.25, 0.25, 0.25, 0.25, 0.25, 0.25, 0.25};

    double rOOJpsiMidCentr0100Vals[] = {0.78, 0.69, 0.65, 0.63, 0.68, 0.72, 0.73};
    double rOOJpsiMidCentr0100Stats[] = {0.025, 0.025, 0.025, 0.025, 0.025, 0.025, 0.025};
    double rOOJpsiMidCentr0100Systs[] = {0.045, 0.045, 0.045, 0.045, 0.045, 0.045, 0.045};

    TGraphErrors *graStatROOJpsiMidCentr0100 = new TGraphErrors(7, ptJpsiMidCentrBinsOO, rOOJpsiMidCentr0100Vals, ptJpsiMidWidthBinsOO, rOOJpsiMidCentr0100Stats);
    SetGraph(graStatROOJpsiMidCentr0100, kBlack, 2, 20, 1, false);
    
    TGraphErrors *graSystROOJpsiMidCentr0100 = new TGraphErrors(7, ptJpsiMidCentrBinsOO, rOOJpsiMidCentr0100Vals, ptJpsiMidSystBinsOO, rOOJpsiMidCentr0100Systs);
    SetGraph(graSystROOJpsiMidCentr0100, kBlack, 2, 20, 1, true);


    TH2D *histGridRaaJpsiFwd1 = new TH2D("histGridRaaJpsiFwd1", ";#it{p}_{T} (GeV/#it{c});#it{R}_{AA}", 100, -0.2, 10.5, 100, 0, 1.7);
    TH2D *histGridRaaJpsiFwd2 = new TH2D("histGridRaaJpsiFwd2", ";#it{p}_{T} (GeV/#it{c});#it{R}_{AA}", 100, -0.2, 10.5, 100, 0, 1.7);
    TH2D *histGridRaaJpsiMid1 = new TH2D("histGridRaaJpsiMid1", ";#it{p}_{T} (GeV/#it{c});#it{R}_{AA}", 100, -0.2, 10.5, 100, 0, 1.7);
    TH2D *histGridRaaJpsiMid2 = new TH2D("histGridRaaJpsiMid2", ";#it{p}_{T} (GeV/#it{c});#it{R}_{AA}", 100, -0.2, 10.5, 100, 0, 1.7);

    TLatex *latexTitle = new TLatex();
    latexTitle->SetTextSize(0.045);
    latexTitle->SetNDC();
    latexTitle->SetTextFont(42);

    TLine *lineUnity = new TLine(0, 1, 10.5, 1);
    lineUnity->SetLineWidth(2);
    lineUnity->SetLineColor(kGray+1);
    lineUnity->SetLineStyle(kDashed);

    // Plots
    TCanvas *canvasRaaJpsiFwd = new TCanvas("canvasRaaJpsiFwd", "", 1200, 600);
    TPad* pad11 = new TPad("pad11", "Theory", 0, 0, 0.5, 1);
    TPad* pad12 = new TPad("pad12", "Data", 0.5, 0, 1, 1);

    pad11->SetTopMargin(0.05);
    pad11->SetBottomMargin(0.15);
    pad11->SetLeftMargin(0.12);
    pad11->SetRightMargin(0.0);

    pad12->SetTopMargin(0.05);
    pad12->SetBottomMargin(0.15);
    pad12->SetLeftMargin(0.0);
    pad12->SetRightMargin(0.10);

    pad11->Draw();
    pad12->Draw();

    pad11->cd();
    histGridRaaJpsiFwd1->Draw();
    lineUnity->Draw("SAME");
    graTHUFwdCentr0100CentrVal->Draw("E3 SAME");
    graTAMUFwdCentr0100Total->Draw("E3 SAME");
    graSystROOJpsiFwdCentr0100->Draw("E2P SAME");
    graStatROOJpsiFwdCentr0100->Draw("P SAME");

    latexTitle->DrawLatex(0.15, 0.88, "ALICE, J/#psi#rightarrow#mu^{+}#mu^{-}, 2.5 < #it{y} < 4");

    TLegend *legendRaa1 = new TLegend(0.15,0.72,0.40,0.85);
    SetLegend(legendRaa1);
    legendRaa1->AddEntry(graTHUFwdCentr0100CentrVal,"Tsinghua Transport, Zhunag et al.","F");
    legendRaa1->AddEntry(graTAMUFwdCentr0100Total,"TAMU Transport, K. Fu et al.","F");
    legendRaa1->Draw();

    pad12->cd();
    histGridRaaJpsiFwd2->Draw();
    lineUnity->Draw("SAME");
    graSystRPbPbJpsiFwdCentr020->Draw("E2P SAME");
    graStatRPbPbJpsiFwdCentr020->Draw("P SAME");
    graSystRPbPbJpsiFwdCentr2040->Draw("E2P SAME");
    graStatRPbPbJpsiFwdCentr2040->Draw("P SAME");
    graSystRPbPbJpsiFwdCentr4090->Draw("E2P SAME");
    graStatRPbPbJpsiFwdCentr4090->Draw("P SAME");
    graSystROOJpsiFwdCentr0100->Draw("E2P SAME");
    graStatROOJpsiFwdCentr0100->Draw("P SAME");

    latexTitle->DrawLatex(0.05, 0.88, "OO, #sqrt{#it{s}_{NN}}=5.36 TeV");

    TLegend *legendRaa2 = new TLegend(0.05,0.80,0.25,0.85);
    SetLegend(legendRaa2);
    legendRaa2->AddEntry(graSystROOJpsiFwdCentr0100,"0#minus100%","FP");
    legendRaa2->Draw();

    latexTitle->DrawLatex(0.45, 0.88, "Pb#minusPb, #sqrt{#it{s}_{NN}}=5.02 TeV");
    TLegend *legendRaa3 = new TLegend(0.45,0.70,0.65,0.85);
    SetLegend(legendRaa3);
    legendRaa3->AddEntry(graSystRPbPbJpsiFwdCentr020,"0#minus20%","FP");
    legendRaa3->AddEntry(graSystRPbPbJpsiFwdCentr2040,"20#minus40%","FP");
    legendRaa3->AddEntry(graSystRPbPbJpsiFwdCentr4090,"40#minus90%","FP");
    legendRaa3->Draw();



    /////////////
    TCanvas *canvasRaaJpsiMid = new TCanvas("canvasRaaJpsiMid", "", 1200, 600);
    TPad* pad21 = new TPad("pad21", "Theory", 0, 0, 0.5, 1);
    TPad* pad22 = new TPad("pad22", "Data", 0.5, 0, 1, 1);

    pad21->SetTopMargin(0.05);
    pad21->SetBottomMargin(0.15);
    pad21->SetLeftMargin(0.12);
    pad21->SetRightMargin(0.0);

    pad22->SetTopMargin(0.05);
    pad22->SetBottomMargin(0.15);
    pad22->SetLeftMargin(0.0);
    pad22->SetRightMargin(0.10);

    pad21->Draw();
    pad22->Draw();

    pad21->cd();
    histGridRaaJpsiMid1->Draw();
    lineUnity->Draw("SAME");
    graTHUMidCentr0100CentrVal->Draw("E3 SAME");
    graTAMUMidCentr0100Total->Draw("E3 SAME");
    graSystROOJpsiMidCentr0100->Draw("E2P SAME");
    graStatROOJpsiMidCentr0100->Draw("P SAME");

    latexTitle->DrawLatex(0.15, 0.88, "ALICE, J/#psi#rightarrow e^{+}e^{-}, |#it{y}| < 0.9");
    legendRaa1->Draw();

    pad22->cd();
    histGridRaaJpsiMid2->Draw();
    lineUnity->Draw("SAME");
    graSystRPbPbJpsiMidCentr010->Draw("E2P SAME");
    graStatRPbPbJpsiMidCentr010->Draw("P SAME");
    graSystRPbPbJpsiMidCentr3050->Draw("E2P SAME");
    graStatRPbPbJpsiMidCentr3050->Draw("P SAME");
    graSystROOJpsiMidCentr0100->Draw("E2P SAME");
    graStatROOJpsiMidCentr0100->Draw("P SAME");

    latexTitle->DrawLatex(0.05, 0.88, "OO, #sqrt{#it{s}_{NN}}=5.36 TeV");
    legendRaa2->Draw();

    latexTitle->DrawLatex(0.45, 0.88, "Pb#minusPb, #sqrt{#it{s}_{NN}}=5.02 TeV");
    TLegend *legendRaa4 = new TLegend(0.45,0.75,0.65,0.85);
    SetLegend(legendRaa4);
    legendRaa4->AddEntry(graSystRPbPbJpsiMidCentr010,"0#minus10%","FP");
    legendRaa4->AddEntry(graSystRPbPbJpsiMidCentr3050,"30#minus50%","FP");
    legendRaa4->Draw();

    canvasRaaJpsiFwd->SaveAs("figures/raa_fwd_vs_theory_vs_PbPb.pdf");
    canvasRaaJpsiMid->SaveAs("figures/raa_mid_vs_theory_vs_PbPb.pdf");

}
////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
TGraphAsymmErrors* DoGraphFromTHU(string fInName) {
    double xMin, xMax, yCentral, yMin, yMax;

    std::ifstream fInFwd(fInName.c_str());

    std::vector<double> xCentrals, exMins, exMaxs, exZeros, yCentrals, eyMins, eyMaxs, eyZeros;
    while (fInFwd >> xMin >> xMax >> yCentral >> yMin >> yMax) {
        double xCentral = (xMax + xMin) / 2.;
        //std::cout << yCentral << std::endl;

        xCentrals.push_back(xCentral);
        exMins.push_back(xCentral - xMin);
        exMaxs.push_back(xMax - xCentral);
        exZeros.push_back(0);
        yCentrals.push_back(yCentral);
        eyMins.push_back((yCentral - yMin));
        eyMaxs.push_back((yMax - yCentral));
        eyZeros.push_back(0);
    }

    TGraphAsymmErrors *graAsymm = new TGraphAsymmErrors(xCentrals.size(), &(xCentrals[0]), &(yCentrals[0]), &(exMins[0]), &(exMaxs[0]), &(eyMins[0]), &(eyMaxs[0]));
    return graAsymm;
}
////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
std::vector<TGraphErrors*> DoGraphFromTAMU(string fInName) {

    std::vector<TGraphErrors*> graphs;

    graphs.push_back(new TGraphErrors()); // prim
    graphs.push_back(new TGraphErrors()); // regen
    graphs.push_back(new TGraphErrors()); // bfeed
    graphs.push_back(new TGraphErrors()); // total

    graphs[0]->SetName("prim");
    graphs[1]->SetName("regen");
    graphs[2]->SetName("bfeed");
    graphs[3]->SetName("total");

    std::ifstream file(fInName);

    if (!file.is_open()) {
        std::cerr << "Error opening file: " << fInName << std::endl;
        return graphs;
    }

    std::string line;
    std::getline(file, line); // Skip header

    int i = 0;

    while (std::getline(file, line)) {

        if (line.empty()) continue;

        std::istringstream iss(line);

        double pT;
        double prim_lower, prim_upper;
        double regen_lower, regen_upper;
        double bfeed_lower, bfeed_upper;
        double total_lower, total_upper;

        if (!(iss >> pT
                  >> prim_lower >> prim_upper
                  >> regen_lower >> regen_upper
                  >> bfeed_lower >> bfeed_upper
                  >> total_lower >> total_upper))
            continue;

        // Calculate central values and uncertainties

        double prim      = (prim_lower + prim_upper) / 2.;
        double prim_err  = (prim_upper - prim_lower) / 2.;

        double regen     = (regen_lower + regen_upper) / 2.;
        double regen_err = (regen_upper - regen_lower) / 2.;

        double bfeed     = (bfeed_lower + bfeed_upper) / 2.;
        double bfeed_err = (bfeed_upper - bfeed_lower) / 2.;

        double total     = (total_lower + total_upper) / 2.;
        double total_err = (total_upper - total_lower) / 2.;

        // Set graph points

        graphs[0]->SetPoint(i, pT, prim);
        graphs[1]->SetPoint(i, pT, regen);
        graphs[2]->SetPoint(i, pT, bfeed);
        graphs[3]->SetPoint(i, pT, total);

        // Set uncertainties

        graphs[0]->SetPointError(i, 0., prim_err);
        graphs[1]->SetPointError(i, 0., regen_err);
        graphs[2]->SetPointError(i, 0., bfeed_err);
        graphs[3]->SetPointError(i, 0., total_err);

        i++;
    }

    // Styling

    graphs[0]->SetLineColorAlpha(kOrange+7, 0.5);
    graphs[0]->SetLineWidth(1);

    graphs[1]->SetFillColorAlpha(kAzure+4, 0.5);
    graphs[1]->SetLineColorAlpha(kAzure+4, 0.5);
    graphs[1]->SetLineWidth(1);

    graphs[2]->SetLineColorAlpha(kGreen+2, 0.5);
    graphs[2]->SetLineWidth(1);

    graphs[3]->SetFillColorAlpha(kRed+1, 0.8);
    graphs[3]->SetLineColorAlpha(kRed+1, 0.8);
    graphs[3]->SetLineWidth(1);

    return graphs;
}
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
////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
void SetLegend(TLegend *legend) {
    legend->SetBorderSize(0);
    legend->SetFillColor(10);
    legend->SetFillStyle(1);
    legend->SetLineStyle(0);
    legend->SetLineColor(0);
    legend->SetTextFont(42);
    legend->SetTextSize(0.045);
}
////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
void SetGraph(TGraphErrors *gra, Color_t color, double size, int style, double alpha = 1, bool fillStyle = false) {
    gra->SetMarkerStyle(style);
    gra->SetMarkerColorAlpha(color, alpha);
    gra->SetMarkerSize(size);
    gra->SetLineColorAlpha(color, alpha);
    gra->SetLineWidth(1);
    if (fillStyle) {gra->SetFillStyle(0);}
}
////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
void SetAsymmGraph(TGraphAsymmErrors *gra, Color_t color, double size, int style, double alpha = 1, bool fillStyle = false) {
    gra->SetMarkerStyle(style);
    gra->SetMarkerColorAlpha(color, alpha);
    gra->SetMarkerSize(size);
    gra->SetLineColorAlpha(color, alpha);
    gra->SetLineWidth(2);
    if (fillStyle) {gra->SetFillStyle(0);}
}