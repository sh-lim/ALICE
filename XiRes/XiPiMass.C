// XiPiMass.C
// mainEx01a.cc가 만든 TTree(T)를 읽어 ALICE acceptance cut을 적용하고,
// 전하 조합별 Xi-pi invariant mass 히스토그램을 pT(Xi pi) bin마다 만든다.
//   - same event : 같은 이벤트의 Xi와 pi 조합 (h_...)
//   - mixed event: 현재 이벤트의 Xi와, Xi가 있었던 이전 이벤트(event pool)의 pi 조합 (hMix_...)
//                  multiplicity 구분 없이 하나의 pool 사용
//
// 실행: root -l -b -q 'XiPiMass.C("file.lst")'
//      (사건이 많으면 컴파일 모드가 훨씬 빠름: 'XiPiMass.C+("file.lst")')
//      file.lst = 입력 ROOT 파일 경로를 한 줄에 하나씩 적은 목록

#include <cmath>
#include <cstdio>
#include <deque>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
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

using namespace std;

// mother가 hadron인지 판단 (parton, diquark, string 제외)
bool isHadronId(int id)
{
  id = abs(id);
  if (id < 100) return false;                                       // quark, gluon, string(92) 등
  if (id > 1000 && id < 10000 && (id / 10) % 10 == 0) return false; // diquark (2101, 2203 ...)
  return true;
}

// mixing pool에 저장하는 pi 정보 (acceptance cut 통과한 것만)
struct PionCand {
  float pt, eta, phi;
  bool plus; // pi+ 이면 true
};

// 전하 조합 index: 0 = Xi- pi+, 1 = Xi+ pi-, 2 = Xi- pi-, 3 = Xi+ pi+
int chargeCombo(bool xiMinus, bool piPlus)
{
  if (xiMinus && piPlus) return 0;
  if (!xiMinus && !piPlus) return 1;
  if (xiMinus && !piPlus) return 2;
  return 3;
}

void XiPiMass(const char* inName = "file.lst", const char* outName = "XiPi_mass.root",
              int nPoolMax = 10) // event pool 크기: 현재 Xi와 섞을 "Xi가 있었던 이전 이벤트" 수
{
  // ---------------- 설정 ----------------
  const double etaMax   = 0.8;   // ALICE 중앙 barrel acceptance
  const double ptPiMin  = 0.15;  // pi 최소 pT [GeV]
  const double ptXiMin  = 0.0;   // Xi 최소 pT [GeV]
  const double yPairMax = 0.5;   // pair rapidity cut
  const bool   rejectSameMother = true; // 같은 hadron에서 붕괴한 쌍(Xi(1530) 등) 제외 → 순수 조합 배경 (same event만 해당)

  // mixed-event 정규화 구간: same event와 mixed event의 개수를 이 질량 구간에서 맞춘 hMixNorm_* 를 추가로 저장
  const double normMin = 2.0, normMax = 2.5; // [GeV/c^2]

  const int nPt = 7;
  double ptEdges[nPt + 1] = {0, 1, 2, 3, 4, 6, 8, 12};

  const double mXi = 1.32171, mPi = 0.13957; // GeV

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
  // h[c][ipt], hMix[c][ipt] : ipt = 0..nPt-1 는 pT bin, ipt = nPt 는 전체 pT
  TFile* fout = new TFile(outName, "recreate");
  TH1D* h[nC][nPt + 1];
  TH1D* hMix[nC][nPt + 1];
  for (int c = 0; c < nC; c++) {
    for (int ipt = 0; ipt <= nPt; ipt++) {
      TString tag   = (ipt < nPt) ? Form("%s_pt%g_%g", cName[c], ptEdges[ipt], ptEdges[ipt + 1])
                                  : Form("%s_ptAll", cName[c]);
      TString title = (ipt < nPt) ? Form("%s, %g < p_{T} < %g GeV/c", cTitle[c], ptEdges[ipt], ptEdges[ipt + 1])
                                  : Form("%s, all p_{T}", cTitle[c]);
      h[c][ipt] = new TH1D("h_" + tag, title + ";m(#Xi#pi) [GeV/c^{2}];pairs / 20 MeV", 150, 0, 3);
      hMix[c][ipt] = new TH1D("hMix_" + tag, title + " (mixed event);m(#Xi#pi) [GeV/c^{2}];pairs / 20 MeV", 150, 0, 3);
      for (TH1D* hh : {h[c][ipt], hMix[c][ipt]}) {
        hh->Sumw2();
        hh->SetLineColor(cColor[c]);
        hh->SetMarkerColor(cColor[c]);
        hh->SetMarkerStyle(20);
        hh->SetMarkerSize(0.5);
      }
      hMix[c][ipt]->SetMarkerStyle(24);
    }
  }
  TH1D* hNev   = new TH1D("hNev", "number of events", 1, 0, 1);
  TH1D* hNevXi = new TH1D("hNevXi", "events with #geq 1 accepted Xi", 1, 0, 1);
  TH1D* hNmixEv = new TH1D("hNmixEv", "number of pool events mixed per Xi event;N_{pool};events", nPoolMax + 1, -0.5, nPoolMax + 0.5);

  // event pool: Xi가 있었던 이전 이벤트들의 pi 목록 (오래된 것부터 앞쪽)
  deque<vector<PionCand>> pool;

  // 한 쌍을 만들어 pair cut을 적용하고 채움
  auto fillPair = [&](TH1D* hArr[nC][nPt + 1], const TLorentzVector& xi, bool xiMinus,
                      float ptPi, float etaPi, float phiPi, bool piPlus) {
    TLorentzVector pi;
    pi.SetPtEtaPhiM(ptPi, etaPi, phiPi, mPi);
    TLorentzVector pair = xi + pi;
    if (fabs(pair.Rapidity()) > yPairMax) return;
    const int c = chargeCombo(xiMinus, piPlus);
    const double m = pair.M(), ptPair = pair.Pt();
    hArr[c][nPt]->Fill(m); // 전체 pT
    for (int ipt = 0; ipt < nPt; ipt++) {
      if (ptPair >= ptEdges[ipt] && ptPair < ptEdges[ipt + 1]) {
        hArr[c][ipt]->Fill(m);
        break;
      }
    }
  };

  // ---------------- 입력 ----------------
  ifstream flist(inName);
  if (!flist.is_open()) {
    cout << "ERROR: cannot open file list " << inName << endl;
    return;
  }
  string inRootName;
  vector<int> xiIdx;
  vector<PionCand> pions;

  while (flist >> inRootName) {
    TFile* fin = TFile::Open(inRootName.c_str());
    if (!fin || fin->IsZombie()) {
      cout << "SKIP (cannot open): " << inRootName << endl;
      continue;
    }
    cout << "OPEN: " << inRootName << endl;

    TTree* T = (TTree*)fin->Get("T");
    if (!T) {
      cout << "SKIP (no tree T): " << inRootName << endl;
      fin->Close();
      continue;
    }
    T->SetBranchAddress("np", &np);
    T->SetBranchAddress("p_id", id);
    T->SetBranchAddress("p_pt", pt);
    T->SetBranchAddress("p_eta", eta);
    T->SetBranchAddress("p_phi", phi);
    T->SetBranchAddress("p_mom1_index", mom);
    T->SetBranchAddress("p_mom1_id", momId);

    // ---------------- 이벤트 루프 ----------------
    const Long64_t nEv = T->GetEntries();
    const Long64_t printEvery = std::max<Long64_t>(1, nEv / 10);
    for (Long64_t iev = 0; iev < nEv; iev++) {
      if (iev % printEvery == 0) cout << iev << " events processed" << endl;

      T->GetEntry(iev);
      if (np > MAX) {
        cout << "WARNING: np = " << np << " > MAX, event skipped" << endl;
        continue;
      }
      hNev->Fill(0.5);

      // accepted Xi, pi 목록
      xiIdx.clear();
      pions.clear();
      for (int i = 0; i < np; i++) {
        if (fabs(eta[i]) > etaMax) continue;
        if (abs(id[i]) == 3312 && pt[i] >= ptXiMin) xiIdx.push_back(i);
        if (abs(id[i]) == 211 && pt[i] >= ptPiMin) pions.push_back({pt[i], eta[i], phi[i], id[i] == 211});
      }
      if (xiIdx.empty()) continue; // Xi가 없는 이벤트는 same/mixed 모두 사용하지 않고 pool에도 넣지 않음
      hNevXi->Fill(0.5);

      for (int i : xiIdx) {
        TLorentzVector xi;
        xi.SetPtEtaPhiM(pt[i], eta[i], phi[i], mXi);
        const bool xiMinus = (id[i] == 3312);

        // same event
        for (int j = 0; j < np; j++) {
          if (abs(id[j]) != 211) continue;
          if (fabs(eta[j]) > etaMax || pt[j] < ptPiMin) continue;
          if (rejectSameMother && mom[j] == mom[i] && isHadronId(momId[i])) continue;
          fillPair(h, xi, xiMinus, pt[j], eta[j], phi[j], id[j] == 211);
        }

        // mixed event: 현재 Xi x pool에 있는 (Xi가 있었던) 다른 이벤트들의 pi
        for (const auto& evPions : pool) {
          for (const auto& p : evPions) {
            fillPair(hMix, xi, xiMinus, p.pt, p.eta, p.phi, p.plus);
          }
        }
      }
      hNmixEv->Fill(pool.size());

      // 현재 이벤트를 pool에 추가 (Xi가 있는 이벤트만), 크기 초과 시 가장 오래된 이벤트 제거
      if (nPoolMax > 0) {
        pool.push_back(pions);
        if ((int)pool.size() > nPoolMax) pool.pop_front();
      }
    }
    printf("events: %lld\n", nEv);
    fin->Close();
  }

  printf("total events: %.0f, events with Xi: %.0f, pool size: %d\n", hNev->GetEntries(), hNevXi->GetEntries(), nPoolMax);

  // ---------------- mixed event 정규화 ----------------
  // same event와 mixed event를 [normMin, normMax] 구간의 pair 수로 맞춘 사본 (hMixNorm_*)
  fout->cd();
  for (int c = 0; c < nC; c++) {
    for (int ipt = 0; ipt <= nPt; ipt++) {
      TH1D* hn = (TH1D*)hMix[c][ipt]->Clone(TString(hMix[c][ipt]->GetName()).ReplaceAll("hMix_", "hMixNorm_"));
      hn->SetTitle(TString(hMix[c][ipt]->GetTitle()) + Form(", normalized in %.2f-%.2f", normMin, normMax));
      const int b1 = hn->FindBin(normMin + 1e-6), b2 = hn->FindBin(normMax - 1e-6);
      const double nMix = hMix[c][ipt]->Integral(b1, b2);
      const double nSame = h[c][ipt]->Integral(b1, b2);
      if (nMix > 0) hn->Scale(nSame / nMix);
    }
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
