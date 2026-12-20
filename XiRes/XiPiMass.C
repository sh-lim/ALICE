// XiPiMass.C
// mainEx01a.cc가 만든 TTree(T)를 읽어 ALICE acceptance cut을 적용하고,
// 전하 조합별 Xi-pi invariant mass 히스토그램을 pT(Xi pi) bin마다 만든다.
//
// 실행: root -l -b -q 'XiPiMass.C("Pythia8_event.root")'
//      (사건이 많으면 컴파일 모드가 훨씬 빠름: 'XiPiMass.C+("Pythia8_event.root")')

#include <cmath>
#include <cstdio>
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TMath.h"
#include "TString.h"
#include "TLorentzVector.h"
#include "TVirtualPad.h"
#include <fstream>

using namespace std;

// mother가 hadron인지 판단 (parton, diquark, string 제외)
bool isHadronId(int id)
{
  id = abs(id);
  if (id < 100) return false;                                   // quark, gluon, string(92) 등
  if (id > 1000 && id < 10000 && (id / 10) % 10 == 0) return false; // diquark (2101, 2203 ...)
  return true;
}

void XiPiMass(const char* inName = "file.lst", const char* outName = "XiPi_mass.root")
{
  // ---------------- 설정 ----------------
  const double etaMax   = 0.8;    // ALICE 중앙 barrel acceptance
  const double ptPiMin  = 0.15;   // pi 최소 pT [GeV]
  const double ptXiMin  = 0.0;    // Xi 최소 pT [GeV]
  const double yPairMax = 0.5;    // pair rapidity cut
  const bool   rejectSameMother = true;  // 같은 hadron에서 붕괴한 쌍(Xi(1530) 등) 제외 → 순수 조합 배경

  const int nPt = 7;
  double ptEdges[nPt + 1] = {0, 1, 2, 3, 4, 6, 8, 12};

  const double mXi = 1.32171, mPi = 0.13957;   // GeV

  // 조합: PDG 3312 = Xi-, -3312 = Xi+
  const int nC = 4;
  const char* cName[nC]  = {"XimPip", "XipPim", "XimPim", "XipPip"};
  const char* cTitle[nC] = {"#Xi^{-}#pi^{+}", "#Xi^{+}#pi^{-}", "#Xi^{-}#pi^{-}", "#Xi^{+}#pi^{+}"};
  const int   cColor[nC] = {kBlue + 1, kRed + 1, kGreen + 2, kOrange + 7};

  const int MAX = 1000;
  int   np;
  int   id[MAX], mom[MAX], momId[MAX];
  float pt[MAX], eta[MAX], phi[MAX];

  // ---------------- 히스토그램 ----------------
  // h[c][ipt] : ipt = 0..nPt-1 는 pT bin, ipt = nPt 는 전체 pT
  TFile* fout = new TFile(outName, "recreate");
  TH1D* h[nC][nPt + 1];
  for (int c = 0; c < nC; c++) {
    for (int ipt = 0; ipt <= nPt; ipt++) {
      TString name  = (ipt < nPt) ? Form("h_%s_pt%g_%g", cName[c], ptEdges[ipt], ptEdges[ipt + 1])
                                  : Form("h_%s_ptAll", cName[c]);
      TString title = (ipt < nPt) ? Form("%s, %g < p_{T} < %g GeV/c", cTitle[c], ptEdges[ipt], ptEdges[ipt + 1])
                                  : Form("%s, all p_{T}", cTitle[c]);
      h[c][ipt] = new TH1D(name, title + ";m(#Xi#pi) [GeV/c^{2}];pairs / 20 MeV", 150, 0, 3);
      h[c][ipt]->SetLineColor(cColor[c]);
      h[c][ipt]->SetMarkerColor(cColor[c]);
      h[c][ipt]->SetMarkerStyle(20);
      h[c][ipt]->SetMarkerSize(0.5);
    }
  }
  TH1D* hNev = new TH1D("hNev", "number of events", 1, 0, 1);

  // ---------------- 입력 ----------------
	ifstream flist;
	flist.open(inName);
	string inRootName;

	while ( flist >> inRootName ){

		TFile* fin = TFile::Open(inRootName.c_str());

		if ( fin->IsOpen() ){
			cout << "OPEN: " << inRootName.c_str() << endl;
		}

		TTree* T = (TTree*)fin->Get("T");

		T->SetBranchAddress("np", &np);
		T->SetBranchAddress("p_id", id);
		T->SetBranchAddress("p_pt", pt);
		T->SetBranchAddress("p_eta", eta);
		T->SetBranchAddress("p_phi", phi);
		T->SetBranchAddress("p_mom1_index", mom);
		T->SetBranchAddress("p_mom1_id", momId);


		// ---------------- 이벤트 루프 ----------------
		Long64_t nEv = T->GetEntries();
		for (Long64_t iev = 0; iev < nEv; iev++) {

			if ( (iev%(nEv/10))==0 ){
				cout << iev << " events processed" << endl;
			}

			T->GetEntry(iev);
			hNev->Fill(0.5);

			for (int i = 0; i < np; i++) {                       // Xi 찾기
				if (abs(id[i]) != 3312) continue;
				if (fabs(eta[i]) > etaMax || pt[i] < ptXiMin) continue;

				TLorentzVector xi;
				xi.SetPtEtaPhiM(pt[i], eta[i], phi[i], mXi);

				for (int j = 0; j < np; j++) {                     // pi 찾기
					if (abs(id[j]) != 211) continue;
					if (fabs(eta[j]) > etaMax || pt[j] < ptPiMin) continue;
					if (rejectSameMother && mom[j] == mom[i] && isHadronId(momId[i])) continue;

					TLorentzVector pi;
					pi.SetPtEtaPhiM(pt[j], eta[j], phi[j], mPi);
					TLorentzVector pair = xi + pi;
					if (fabs(pair.Rapidity()) > yPairMax) continue;

					bool xiMinus = (id[i] == 3312);
					bool piPlus  = (id[j] == 211);
					int c;
					if      ( xiMinus &&  piPlus) c = 0;   // Xi- pi+
					else if (!xiMinus && !piPlus) c = 1;   // Xi+ pi-
					else if ( xiMinus && !piPlus) c = 2;   // Xi- pi-
					else                          c = 3;   // Xi+ pi+

					double m = pair.M(), ptPair = pair.Pt();
					h[c][nPt]->Fill(m);                                   // 전체 pT
					for (int ipt = 0; ipt < nPt; ipt++)
						if (ptPair >= ptEdges[ipt] && ptPair < ptEdges[ipt + 1]) h[c][ipt]->Fill(m);
				}
			}
		}
		printf("events: %lld\n", nEv);

		fin->Close();
	}


  // ---------------- 그리기 ----------------
	/*
  gStyle->SetOptStat(0);
  gStyle->SetOptTitle(0);          // 제목은 아래 TLatex로 표시
  gStyle->SetPaperSize(29.7, 14.85); // PDF 페이지를 캔버스 비율(2:1)에 맞춤
  TCanvas* cv = new TCanvas("cv", "Xi pi mass", 1600, 800);
  cv->Divide(4, 2);
  for (int ipt = 0; ipt <= nPt; ipt++) {
    cv->cd(ipt + 1);
    gPad->SetLeftMargin(0.14);
    double ymax = 0;
    for (int c = 0; c < nC; c++) ymax = TMath::Max(ymax, h[c][ipt]->GetMaximum());

    TLegend* leg = new TLegend(0.55, 0.6, 0.88, 0.88);
    leg->SetBorderSize(0);
    for (int c = 0; c < nC; c++) {
      h[c][ipt]->SetMaximum(1.2 * ymax);
      h[c][ipt]->GetXaxis()->SetRangeUser(1.4, 3.0);
      h[c][ipt]->Draw(c == 0 ? "E" : "E same");
      leg->AddEntry(h[c][ipt], Form("%s (%.0f)", cTitle[c], h[c][ipt]->GetEntries()), "lp");
    }
    leg->Draw();
    TLatex tx; tx.SetNDC(); tx.SetTextSize(0.05);
    tx.DrawLatex(0.15, 0.92, (ipt < nPt) ? Form("%g < p_{T}(#Xi#pi) < %g GeV/c", ptEdges[ipt], ptEdges[ipt + 1])
                                         : "all p_{T}");
  }
  cv->SaveAs("XiPi_mass.pdf");
	*/

  fout->Write();
  fout->Close();
}
