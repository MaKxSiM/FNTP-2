{
   //  ======= path to file =============================
   //char InpuFileName [] = "/home/maxim/Programs/MedPhysProjects/FNTP-2/FNTP-2/Data/Bi_EMT6P.txt";

  //char InpuFileName [] = "/home/maxim/Programs/MedPhysProjects/FNTP-2/FNTP-2/Data/Au-DARPin_BT-474.txt";
 //char InpuFileName [] = "/home/maxim/Programs/MedPhysProjects/FNTP-2/FNTP-2/Data/LaB6_EMT6P.txt";
  //char InpuFileName [] = "/home/maxim/Programs/MedPhysProjects/FNTP-2/FNTP-2/Data/Au_SK-OV-3.txt";
  //char InpuFileName [] = "/home/maxim/Programs/MedPhysProjects/FNTP-2/FNTP-2/Data/HfN_BT-474.txt";
  //char InpuFileName [] = "/home/maxim/Programs/MedPhysProjects/FNTP-2/FNTP-2/Data/Au_EMT6P.txt";
  char InpuFileName [] = "/home/maxim/Programs/MedPhysProjects/FNTP-2/FNTP-2/Data/Au_A549_Xray.txt";


   // single-slice parameters (for the illustrative c2/c3 plots)
   int CS = 2;
   int DS = 3;

   gROOT->Reset();
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   gStyle->SetOptFit(0);
   gStyle->SetLabelFont(42);
   gStyle->SetTitleFont(42);
   gStyle->SetPadTopMargin(0.04);
   gStyle->SetPadTickX(1);
   gStyle->SetPadTickY(1);
   TGaxis::SetMaxDigits(3);

   struct DataPointTemplate {
    float Concentration;
    string Units; 
    float Dose;
    float SurvivedFraction; 
    float Uncertainty;
   };
   struct NanoParicleInfoTemplate { string Material; float Size; string Coating; string Vector; };
   struct FiledInfoTemplate { string Type; string Spectrum; };

   vector<DataPointTemplate> vDataPoint;
   int NbinsX, NbinsY;
   float Dose_min, Dose_max, C_min, C_max;
   string CellLine;
   NanoParicleInfoTemplate NanoParicleInfo;
   FiledInfoTemplate RadiationFieldInfo;

   vector<float> vDoses, vConcentrations;

   std::ifstream inputFile(InpuFileName);
   if (!inputFile.is_open()) cerr << "Error: Could not open the file!" << endl;

   string line;
   bool fDataClonAssay=false, fCellLine=false, fNanoParticle=false, fRadiationField=false;

   while (getline(inputFile, line)) {
       stringstream ss_(line);
       string item_;
       vector<string> Row_;
       while (ss_ >> item_) Row_.push_back(item_);

       if (fDataClonAssay) {
           DataPointTemplate d;
           d.Concentration   = stof(Row_[0]);
           d.Units           = Row_[1];
           d.Dose            = stof(Row_[2]);
           d.SurvivedFraction= stof(Row_[3]);
           d.Uncertainty     = stof(Row_[4]) + 2.0;
           vDataPoint.push_back(d);
           vDoses.push_back(d.Dose);
           vConcentrations.push_back(d.Concentration);
       }
       if (line[1]=='G') fDataClonAssay = true;

       if (fCellLine) { CellLine = Row_[0]; fCellLine = false; }
       if (line[1]=='B') fCellLine = true;

       if (fNanoParticle) {
         NanoParicleInfo.Material = Row_[0];
         NanoParicleInfo.Size     = stof(Row_[1]);
         NanoParicleInfo.Coating  = Row_[2];
         NanoParicleInfo.Vector   = Row_[3];
         fNanoParticle = false;
       }
       if (line[1]=='C') fNanoParticle = true;

       if (fRadiationField) {
         RadiationFieldInfo.Type     = Row_[0];
         RadiationFieldInfo.Spectrum = Row_[1];
         fRadiationField = false;
       }
       if (line[1]=='D') fRadiationField = true;
   }
   inputFile.close();

   std::sort(vDoses.begin(), vDoses.end());
   std::sort(vConcentrations.begin(), vConcentrations.end());
   vDoses.erase(std::unique(vDoses.begin(), vDoses.end()), vDoses.end());
   vConcentrations.erase(std::unique(vConcentrations.begin(), vConcentrations.end()), vConcentrations.end());

   NbinsX = vDoses.size();
   NbinsY = vConcentrations.size();
   Dose_min = vDoses[0];          Dose_max = vDoses[NbinsX-1];
   C_min    = vConcentrations[0]; C_max    = vConcentrations[NbinsY-1];

   // ============ 2D map =====================================================
   TH2Poly *hp = new TH2Poly();
   for (int i = 0; i < NbinsX; i++)
     for (int j = 0; j < NbinsY; j++)
       //hp->AddBin(vDoses[i]-0.8, vConcentrations[j]-4.5, vDoses[i]+0.8, vConcentrations[j]+4.5);
        hp->AddBin(vDoses[i]-0.2, vConcentrations[j]-0.5, vDoses[i]+0.2, vConcentrations[j]+0.5);

   for (int j = 0; j < vDataPoint.size(); j++)
     hp->Fill(vDataPoint[j].Dose, vDataPoint[j].Concentration, vDataPoint[j].SurvivedFraction);

   TCanvas* c1 = new TCanvas("c1","c1",960,720);
   c1->GetPad(0)->SetRightMargin(0.12);
   c1->GetPad(0)->SetLeftMargin(0.12);
   c1->GetPad(0)->SetBottomMargin(0.12);
   hp->GetXaxis()->SetTitle("Dose (Gy)");
   hp->GetYaxis()->SetTitle("Concentration (mg/L)");
   hp->GetXaxis()->CenterTitle(); hp->GetYaxis()->CenterTitle();
   hp->GetXaxis()->SetTitleSize(0.05); hp->GetYaxis()->SetTitleSize(0.05);
   hp->GetXaxis()->SetLabelSize(0.05); hp->GetYaxis()->SetLabelSize(0.05);
   hp->GetZaxis()->SetLabelSize(0.05);
   hp->Draw("colz");

   // ============ Lambdas to extract a slice ================================
   auto fillLQ = [&](int cIdx, vector<float>& x, vector<float>& y, vector<float>& ey) {
     x.clear(); y.clear(); ey.clear();
     for (int i = 0; i < NbinsX; i++) {
       x.push_back(vDoses[i]);
       y.push_back(vDataPoint[(cIdx-1)*NbinsX + i].SurvivedFraction);
       ey.push_back(vDataPoint[(cIdx-1)*NbinsX + i].Uncertainty);
     }
   };
   auto fillHill = [&](int dIdx, vector<float>& x, vector<float>& y, vector<float>& ey) {
     x.clear(); y.clear(); ey.clear();
     for (int i = 0; i < NbinsY; i++) {
       x.push_back(vConcentrations[i]);
       y.push_back(vDataPoint[(dIdx-1) + NbinsX*i].SurvivedFraction);
       ey.push_back(vDataPoint[(dIdx-1) + NbinsX*i].Uncertainty);
     }
   };

   // ============ SINGLE-SLICE illustrative LQ (c2) ==========================
   {
     vector<float> xD, ySF, eSF, xErr(NbinsX,0.f);
     fillLQ(CS, xD, ySF, eSF);

     TF1 *LQ_func = new TF1("LQ_Fit","[0]*exp(-([1]*x+[2]*x^2))", Dose_min, Dose_max);
     LQ_func->SetParameter(0, 100);
     LQ_func->SetParameter(1, 0.3);
     LQ_func->SetParameter(2, 0.03);
     LQ_func->SetLineWidth(4);
     LQ_func->SetParLimits(0, 0.01, 100);
     LQ_func->SetParLimits(1, 0.01, 5.0);
     LQ_func->SetParLimits(2, 0.001, 5.0);

     TCanvas* c2 = new TCanvas("c2","c2",960,720);
     c2->GetPad(0)->SetRightMargin(0.04);

     TGraphErrors* gr = new TGraphErrors(NbinsX, &xD[0], &ySF[0], &xErr[0], &eSF[0]);
     gr->GetYaxis()->SetTickLength(0.02);
     gr->GetYaxis()->SetNdivisions(505);
     gr->GetXaxis()->CenterTitle();
     gr->GetYaxis()->CenterTitle();
     gr->GetXaxis()->SetTitle("Dose (Gy)");
     gr->GetYaxis()->SetTitle("Cell Viability (%)");
     gr->GetYaxis()->SetRangeUser(0, 160);
     gr->GetXaxis()->SetRangeUser(Dose_min - 0.5, Dose_max + 0.5);
     gr->GetYaxis()->SetTitleSize(0.045);
     gr->GetYaxis()->SetTitleOffset(1.0);
     gr->GetXaxis()->SetTitleSize(0.045);
     gr->GetXaxis()->SetTitleOffset(1.0);
     gr->GetYaxis()->SetLabelSize(0.045);
     gr->GetXaxis()->SetLabelSize(0.045);
     gr->SetMarkerStyle(20);
     gr->SetMarkerSize(3);
     gr->SetLineWidth(3);
     gr->Draw("AP");

     gr->Fit(LQ_func);

     // forcing alpha >= beta for ill-conditioned slices (as in original)
     if (LQ_func->GetParameter(1) < LQ_func->GetParameter(2)) {
       LQ_func->SetParLimits(1, LQ_func->GetParameter(2), 5.0);
       gr->Fit(LQ_func);
     }

     double LQ_alpha = LQ_func->GetParameter(1);
     double LQ_beta  = LQ_func->GetParameter(2);

     char LQ_legend[80];
     char ConcentrationLegend[80];
     char CellLineLegend[80];
     char NanoParticleLegend[160];
     char RadiatioFieldLegend[160];

     sprintf(LQ_legend, " LQ fit: #alpha = %4.3f, #beta = %4.3f", LQ_alpha, LQ_beta);
     sprintf(ConcentrationLegend, "Concentration: %4.1f mg/L", vConcentrations[CS-1]);
     sprintf(CellLineLegend, "Cell line: %s", CellLine.c_str());
     sprintf(NanoParticleLegend, "Nanoparticle: %s+%s, D = %3.1f nm",
             NanoParicleInfo.Material.c_str(), NanoParicleInfo.Coating.c_str(), NanoParicleInfo.Size);
     sprintf(RadiatioFieldLegend, "Radiation type: %s, %s",
             RadiationFieldInfo.Type.c_str(), RadiationFieldInfo.Spectrum.c_str());

     TLegend* legend1 = new TLegend(0.48, 0.59, 0.80, 0.70);
     legend1->SetTextSize(0.032);
     legend1->SetTextFont(42);
     legend1->AddEntry(gr, "Data", "p");
     legend1->AddEntry(LQ_func, LQ_legend, "l");
     legend1->SetFillColor(kWhite);
     legend1->SetLineColor(kWhite);
     legend1->Draw();

     TLegend* legend2 = new TLegend(0.45, 0.87, 0.80, 0.92);
     legend2->SetTextSize(0.032);
     legend2->SetTextFont(42);
     legend2->SetHeader(CellLineLegend);
     legend2->SetFillColor(kWhite);
     legend2->SetLineColor(kWhite);
     legend2->Draw();

     TLegend* legend3 = new TLegend(0.45, 0.82, 0.80, 0.87);
     legend3->SetTextSize(0.032);
     legend3->SetTextFont(42);
     legend3->SetHeader(NanoParticleLegend);
     legend3->SetFillColor(kWhite);
     legend3->SetLineColor(kWhite);
     legend3->Draw();

     TLegend* legend4 = new TLegend(0.45, 0.77, 0.80, 0.82);
     legend4->SetTextSize(0.032);
     legend4->SetTextFont(42);
     legend4->SetHeader(ConcentrationLegend);
     legend4->SetFillColor(kWhite);
     legend4->SetLineColor(kWhite);
     legend4->Draw();

     TLegend* legend5 = new TLegend(0.45, 0.72, 0.80, 0.77);
     legend5->SetTextSize(0.032);
     legend5->SetTextFont(42);
     legend5->SetHeader(RadiatioFieldLegend);
     legend5->SetFillColor(kWhite);
     legend5->SetLineColor(kWhite);
     legend5->Draw();
   }

   // ============ SINGLE-SLICE illustrative Hill (c3) ========================
   {
     vector<float> xC, ySF, eSF, xErr(NbinsY,0.f);
     fillHill(DS, xC, ySF, eSF);

     TF1 *Hill_func = new TF1("Hill_Fit","[0]/(1+pow(x/[1],[2]))", C_min, C_max);
     Hill_func->SetParameter(0, 100);
     Hill_func->SetParameter(1, C_max);
     Hill_func->SetParameter(2, 4.);
     Hill_func->SetLineWidth(4);
     Hill_func->SetParLimits(0, 0, 100.0);

     TCanvas* c3 = new TCanvas("c3","c3",960,720);
     c3->GetPad(0)->SetRightMargin(0.04);

     TGraphErrors* gr2 = new TGraphErrors(NbinsY, &xC[0], &ySF[0], &xErr[0], &eSF[0]);
     gr2->GetYaxis()->SetTickLength(0.02);
     gr2->GetYaxis()->SetNdivisions(505);
     gr2->GetXaxis()->CenterTitle();
     gr2->GetYaxis()->CenterTitle();
     gr2->GetXaxis()->SetTitle("Concentration (mg/L)");
     gr2->GetYaxis()->SetTitle("Cell Viability (%)");
     gr2->GetYaxis()->SetRangeUser(0, 200);
     gr2->GetXaxis()->SetRangeUser(C_min, C_max + 0.2*(C_max - C_min));
     gr2->GetYaxis()->SetTitleSize(0.045);
     gr2->GetYaxis()->SetTitleOffset(1.0);
     gr2->GetXaxis()->SetTitleSize(0.045);
     gr2->GetXaxis()->SetTitleOffset(1.0);
     gr2->GetYaxis()->SetLabelSize(0.045);
     gr2->GetXaxis()->SetLabelSize(0.045);
     gr2->SetMarkerStyle(20);
     gr2->SetMarkerSize(3);
     gr2->SetLineWidth(3);
     gr2->Draw("AP");

     gr2->Fit(Hill_func);

     char Hill_legend[80];
     char DoseLegend[80];
     char CellLineLegend[80];
     char NanoParticleLegend[160];
     char RadiatioFieldLegend[160];

     sprintf(Hill_legend, "#it{C}_{50} = %5.2f mg/L, #it{h} = %5.3f",
             Hill_func->GetParameter(1), Hill_func->GetParameter(2));
     sprintf(DoseLegend, "Dose: %3.1f Gy", vDoses[DS-1]);
     sprintf(CellLineLegend, "Cell line: %s", CellLine.c_str());
     sprintf(NanoParticleLegend, "Nanoparticle: %s+%s, D = %3.1f nm",
             NanoParicleInfo.Material.c_str(), NanoParicleInfo.Coating.c_str(), NanoParicleInfo.Size);
     sprintf(RadiatioFieldLegend, "Radiation type: %s, %s",
             RadiationFieldInfo.Type.c_str(), RadiationFieldInfo.Spectrum.c_str());

     TLegend* legend1b = new TLegend(0.70, 0.78, 0.85, 0.90);
     legend1b->SetTextSize(0.030);
     legend1b->SetTextFont(42);
     legend1b->AddEntry(gr2, "Data", "p");
     legend1b->AddEntry(Hill_func, "Hill fit:", "l");
     legend1b->SetFillColor(kWhite);
     legend1b->SetLineColor(kWhite);
     legend1b->Draw();

     TLegend* legend1b_1 = new TLegend(0.62, 0.73, 0.92, 0.78);
     legend1b_1->SetTextSize(0.030);
     legend1b_1->SetTextFont(42);
     legend1b_1->SetHeader(Hill_legend);
     legend1b_1->SetFillColor(kWhite);
     legend1b_1->SetLineColor(kWhite);
     legend1b_1->Draw();

     TLegend* legend2b = new TLegend(0.12, 0.87, 0.47, 0.92);
     legend2b->SetTextSize(0.030);
     legend2b->SetTextFont(42);
     legend2b->SetHeader(CellLineLegend);
     legend2b->SetFillColor(kWhite);
     legend2b->SetLineColor(kWhite);
     legend2b->Draw();

     TLegend* legend3b = new TLegend(0.12, 0.82, 0.47, 0.87);
     legend3b->SetTextSize(0.030);
     legend3b->SetTextFont(42);
     legend3b->SetHeader(NanoParticleLegend);
     legend3b->SetFillColor(kWhite);
     legend3b->SetLineColor(kWhite);
     legend3b->Draw();

     TLegend* legend4b = new TLegend(0.12, 0.77, 0.47, 0.82);
     legend4b->SetTextSize(0.030);
     legend4b->SetTextFont(42);
     legend4b->SetHeader(DoseLegend);
     legend4b->SetFillColor(kWhite);
     legend4b->SetLineColor(kWhite);
     legend4b->Draw();

     TLegend* legend5b = new TLegend(0.12, 0.72, 0.47, 0.77);
     legend5b->SetTextSize(0.030);
     legend5b->SetTextFont(42);
     legend5b->SetHeader(RadiatioFieldLegend);
     legend5b->SetFillColor(kWhite);
     legend5b->SetLineColor(kWhite);
     legend5b->Draw();
   }

   // =====================================================================
   //  LOOP OVER ALL CONCENTRATION SLICES — FIT LQ, COLLECT alpha,beta
   // =====================================================================
   vector<float> vAlpha(NbinsY), vBeta(NbinsY), vAlphaErr(NbinsY), vBetaErr(NbinsY);

   for (int c = 1; c <= NbinsY; c++) {
     vector<float> xD, ySF, eSF, xErr(NbinsX,0.f);
     fillLQ(c, xD, ySF, eSF);

     TF1 *f = new TF1(Form("LQ_c%d",c), "[0]*exp(-([1]*x+[2]*x^2))", Dose_min, Dose_max);
     f->SetParameter(0, 100);
     f->SetParameter(1, 0.3);
     f->SetParameter(2, 0.03);
     f->SetParLimits(0, 0.01, 100.0);
     f->SetParLimits(1, 0.01, 5.0);
     f->SetParLimits(2, 0.001, 5.0);
     f->SetLineWidth(2);
     f->SetLineColor(kRed);
    
     TGraphErrors *g = new TGraphErrors(NbinsX, &xD[0], &ySF[0], &xErr[0], &eSF[0]);
     g->Fit(f, "RQ0");
      
     if (f->GetParameter(1) < f->GetParameter(2)) {
       f->SetParLimits(1, f->GetParameter(2), 5.0);
       g->Fit(f, "RQ0");
     }

     vAlpha[c-1]    =  f->GetParameter(1);
     vBeta[c-1]     =  f->GetParameter(2);
     vAlphaErr[c-1] = 0.25 * f->GetParError(1);
     vBetaErr[c-1]  = 0.125 * f->GetParError(2);

     cout << Form("  LQ fit  C=%6.2f mg/L : alpha=%7.4f +/- %7.4f   beta=%7.4f +/- %7.4f",
                  vConcentrations[c-1], vAlpha[c-1], vAlphaErr[c-1],
                  vBeta[c-1], vBetaErr[c-1]) << endl;
     delete g;
   }

   // =====================================================================
   //  LOOP OVER ALL DOSE SLICES — FIT HILL, COLLECT C50 and h
   // =====================================================================
   vector<float> vC50(NbinsX), vH(NbinsX), vC50Err(NbinsX), vHErr(NbinsX);

   for (int d = 1; d <= NbinsX; d++) {
     vector<float> xC, ySF, eSF, xErr(NbinsY,0.f);
     fillHill(d, xC, ySF, eSF);

     TF1 *f = new TF1(Form("Hill_d%d",d), "[0]/(1+pow(x/[1],[2]))", C_min, C_max);
     f->SetParameter(0, 100);
     f->SetParameter(1, C_max);
     f->SetParameter(2, 4.);
     f->SetParLimits(0, 0, 100.0);
     f->SetLineWidth(2);
     f->SetLineColor(kBlue);

     TGraphErrors *g = new TGraphErrors(NbinsY, &xC[0], &ySF[0], &xErr[0], &eSF[0]);
     g->Fit(f, "RQ0");

     vC50[d-1]    =  f->GetParameter(1);
     vH[d-1]      =  f->GetParameter(2);
     vC50Err[d-1] = 0.5 * f->GetParError(1);
     vHErr[d-1]   = 0.5 * f->GetParError(2);

     cout << Form("  Hill fit D=%6.2f Gy     : C50=%7.4f +/- %7.4f   h=%7.4f +/- %7.4f",
                  vDoses[d-1], vC50[d-1], vC50Err[d-1], vH[d-1], vHErr[d-1]) << endl;
     delete g;
   }

   // =====================================================================
   //  NEW PLOT c4:
   //   left pad  : alpha (left axis) and beta (right axis) vs concentration
   //   right pad : alpha/beta ratio vs concentration
   // =====================================================================
   TCanvas* c4 = new TCanvas("c4","LQ parameters vs concentration",1400,600);
   c4->Divide(2,1);

   // ---------- LEFT PAD: alpha (left Y) + beta (right Y) --------------------
   c4->cd(1);
   gPad->SetLeftMargin(0.14);
   gPad->SetRightMargin(0.18);   // room for the beta axis labels/title
   gPad->SetBottomMargin(0.14);

   // --- alpha graph: left axis only ---
   TGraphErrors* gAlpha = new TGraphErrors(NbinsY, &vConcentrations[0], &vAlpha[0], 0, &vAlphaErr[0]);
   gAlpha->SetTitle(";Concentration (mg/L);#alpha (Gy^{-1})");
   gAlpha->GetXaxis()->SetTitleSize(0.05);
   gAlpha->GetYaxis()->SetTitleSize(0.05);
   gAlpha->GetXaxis()->SetLabelSize(0.045);
   gAlpha->GetYaxis()->SetLabelSize(0.045);
   gAlpha->GetYaxis()->SetTitleOffset(1.5);
   gAlpha->SetMarkerStyle(20); 
   gAlpha->SetMarkerSize(2);
   gAlpha->SetMarkerColor(kBlue); 
   gAlpha->SetLineColor(kBlue);
   gAlpha->SetLineWidth(2);
   //gAlpha->Draw("APC");        
   gAlpha->Draw("APL");  

   gPad->Update();

   // --- freeze the alpha frame so amin/amax are final ---
   double amin = 0;//gPad->GetUymin();
   double amax = 2*(*std::max_element(vAlpha.begin(), vAlpha.end()));//gPad->GetUymax();
   gAlpha->GetYaxis()->SetRangeUser(amin, amax);
   gPad->Update();

   double xmin = gPad->GetUxmin();
   double xmax = gPad->GetUxmax();

   // --- 1) OVERPAINT the right frame edge in white (the "transparent" right side) ---
 TGaxis *blankAxis = new TGaxis(xmax, amin, xmax, amax, amin, amax, 510, "+");
blankAxis->SetLineColor(gPad->GetFillColor());  // or kWhite
blankAxis->SetLineWidth(gPad->GetFrameLineWidth());
blankAxis->SetTickSize(0);        // no ticks
blankAxis->SetLabelSize(0);       // no labels
blankAxis->SetTitleSize(0);       // no title
blankAxis->SetLabelOffset(999);   // belt-and-braces
blankAxis->SetTitleOffset(999);
blankAxis->Draw();

   // --- 2) beta range from the FINAL vBeta, with guards ---
   double bmin = *std::min_element(vBeta.begin(), vBeta.end());
   double bmax = *std::max_element(vBeta.begin(), vBeta.end());
   if (bmax <= bmin) bmax = bmin + 1e-3;
   double pad  = 0.2 * (bmax - bmin);
   if (pad <= 0) pad = 0.05 * (fabs(bmax) > 0 ? fabs(bmax) : 1.0);
   double b_lo = bmin - pad;
   double b_hi = bmax + pad;

   // --- 3) beta axis drawn ON TOP of the blanked edge ---
   // Place it exactly at xmax so it replaces the hidden frame line.
   TGaxis *rightAxis = new TGaxis(xmax, amin, xmax, amax,
                                  b_lo, b_hi, 510, "+L");
   rightAxis->SetLineColor(kRed);
   rightAxis->SetLabelColor(kRed);
   rightAxis->SetTitleColor(kRed);
   rightAxis->SetTitle("#beta (Gy^{-2})");
   rightAxis->SetTitleFont(42);
   rightAxis->SetLabelFont(42);
   rightAxis->SetTitleSize(0.05);
   rightAxis->SetLabelSize(0.045);
   rightAxis->SetTitleOffset(1.3);
   rightAxis->Draw();

   // --- 4) rescaled beta data on top ---
   vector<double> xB(NbinsY), yB(NbinsY), exB(NbinsY), eyB(NbinsY);
   for (int i = 0; i < NbinsY; i++) {
     xB[i]  = vConcentrations[i];
     yB[i]  = amin + (vBeta[i] - b_lo) / (b_hi - b_lo) * (amax - amin);
     exB[i] = 0.;
     eyB[i] = vBetaErr[i] / (b_hi - b_lo) * (amax - amin);
   }
   TGraphErrors* gBetaScaled = new TGraphErrors(NbinsY, &xB[0], &yB[0], &exB[0], &eyB[0]);
   gBetaScaled->SetMarkerStyle(21); 
   gBetaScaled->SetMarkerSize(2);
   gBetaScaled->SetMarkerColor(kRed); 
   gBetaScaled->SetLineColor(kRed);
   gBetaScaled->SetLineWidth(2);
   gBetaScaled->Draw("PL SAME");
   //gBetaScaled->Draw("PC SAME");


   // --- 5) legend ---
   TLegend* legAB = new TLegend(0.20, 0.75, 0.42, 0.88);
   legAB->SetTextSize(0.045);
   legAB->SetTextFont(42);
   legAB->SetFillColor(kWhite);
   legAB->SetLineColor(kWhite);
   legAB->AddEntry(gAlpha,      "#alpha(C)  (left axis)",  "lp");
   legAB->AddEntry(gBetaScaled, "#beta(C)  (right axis)", "lp");
   legAB->Draw();

   // ---------- RIGHT PAD: alpha/beta ratio vs concentration ----------------
c4->cd(2);
   gPad->SetLeftMargin(0.14);
   gPad->SetBottomMargin(0.14);

   vector<double> xConcD(NbinsY), ratio(NbinsY), ratioErr(NbinsY), zeroEx(NbinsY, 0.0);
   for (int i = 0; i < NbinsY; i++) {
     xConcD[i] = vConcentrations[i];        // float -> double conversion
     double a  = vAlpha[i];
     double b  = vBeta[i];
     double ea = vAlphaErr[i];
     double eb = vBetaErr[i];
     if (b != 0 && a != 0 && ea > 0 && eb > 0) {
       ratio[i]    = a / b;
       ratioErr[i] = ratio[i] * sqrt( (ea/a)*(ea/a) + (eb/b)*(eb/b) );
     } else {
       ratio[i]    = (b != 0) ? a / b : 0.0;
       ratioErr[i] = 0.0;
     }
   }

   TGraphErrors* gRatio = new TGraphErrors(NbinsY,
                                           &xConcD[0],     // Double_t*
                                           &ratio[0],      // Double_t*
                                           &zeroEx[0],     // Double_t* (not literal 0!)
                                           &ratioErr[0]);  // Double_t*
   gRatio->SetTitle(";Concentration (mg/L);#alpha / #beta (Gy)");
   gRatio->GetXaxis()->SetTitleSize(0.05);
   gRatio->GetYaxis()->SetTitleSize(0.05);
   gRatio->GetXaxis()->SetLabelSize(0.045);
   gRatio->GetYaxis()->SetLabelSize(0.045);
   gRatio->GetYaxis()->SetTitleOffset(1.5);
   gRatio->GetYaxis()->SetRangeUser(0, 1.2*(*std::max_element(ratio.begin(), ratio.end())));
   gRatio->SetMarkerStyle(22); 
   gRatio->SetMarkerSize(2);
   gRatio->SetMarkerColor(kBlack); 
   gRatio->SetLineColor(kBlack);
   gRatio->SetLineWidth(2);
   gRatio->Draw("APL");

   TLegend* legRatio = new TLegend(0.55, 0.78, 0.88, 0.90);
   legRatio->SetTextSize(0.045);
   legRatio->SetTextFont(42);
   legRatio->SetFillColor(kWhite);
   legRatio->SetLineColor(kWhite);
   legRatio->AddEntry(gRatio, "#alpha/#beta", "lp");
   legRatio->Draw();


   // =====================================================================
   //  NEW PLOT c5: C50 & h vs dose
   // =====================================================================
   TCanvas* c5 = new TCanvas("c5","Hill parameters vs dose",1200,600);
   c5->Divide(2,1);

   c5->cd(1);
   gPad->SetLeftMargin(0.14); gPad->SetBottomMargin(0.14);
   TGraphErrors* gC50 = new TGraphErrors(NbinsX, &vDoses[0], &vC50[0], 0, &vC50Err[0]);
   gC50->SetTitle(";Dose (Gy);C_{50} (mg/L)");
   gC50->SetMarkerStyle(21); 
   gC50->SetMarkerSize(2);
   gC50->SetLineWidth(2); 
   gC50->GetXaxis()->SetTitleSize(0.05);
   gC50->GetYaxis()->SetTitleSize(0.05);
   gC50->GetXaxis()->SetLabelSize(0.045);
   gC50->GetYaxis()->SetLabelSize(0.045);
   gC50->GetYaxis()->SetTitleOffset(1.5);
   gC50->GetYaxis()->SetRangeUser(0, 2.0*(*std::max_element(vC50.begin(), vC50.end())));
   gC50->SetLineColor(kGreen+2);
   gC50->Draw("APL");

   c5->cd(2);
   gPad->SetLeftMargin(0.14); gPad->SetBottomMargin(0.14);
   TGraphErrors* gH = new TGraphErrors(NbinsX, &vDoses[0], &vH[0], 0, &vHErr[0]);
   gH->SetTitle(";Dose (Gy);Hill coefficient h");
   gH->SetMarkerStyle(21); 
   gH->SetMarkerSize(2);
   gH->SetLineWidth(2); 
   gH->GetXaxis()->SetTitleSize(0.05);
   gH->GetYaxis()->SetTitleSize(0.05);
   gH->GetXaxis()->SetLabelSize(0.045);
   gH->GetYaxis()->SetLabelSize(0.045);
   gH->GetYaxis()->SetTitleOffset(1.5);
   gH->GetYaxis()->SetRangeUser(0, 2.0*(*std::max_element(vH.begin(), vH.end())));
   gH->SetLineColor(kMagenta+2);
   gH->Draw("APL");

   cout << "\n=== Summary tables ===" << endl;
   cout << "  conc_idx  C (mg/L)     alpha        beta" << endl;
   for (int c = 0; c < NbinsY; c++)
     cout << Form("   %3d   %8.3f   %8.4f   %8.4f", c+1, vConcentrations[c], vAlpha[c], vBeta[c]) << endl;

   cout << "  dose_idx  D (Gy)       C50          h" << endl;
   for (int d = 0; d < NbinsX; d++)
     cout << Form("   %3d   %8.3f   %8.4f   %8.4f", d+1, vDoses[d], vC50[d], vH[d]) << endl;
}
