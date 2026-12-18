"""
AnaSecondaryHits.py
--------------------
Reads tree4 from tree.root and produces separate KE and Edep plots
for each secondary particle species: protons, neutrons, pions, kaons, muons.

Output (PNG only):
  proton_KE.png   proton_Edep.png
  neutron_KE.png  neutron_Edep.png
  pion_KE.png     pion_Edep.png
  kaon_KE.png     kaon_Edep.png
  muon_KE.png     muon_Edep.png

Usage:
    python3 AnaSecondaryHits.py [tree.root]
"""

import sys
import ROOT

ROOT.gROOT.SetBatch(True)
ROOT.gStyle.SetOptStat(1)
ROOT.gStyle.SetPadTickX(1)
ROOT.gStyle.SetPadTickY(1)

if len(sys.argv) < 2:
    print("Usage: python3 AnaSecondaryHits.py /path/to/tree_merged.root")
    sys.exit(1)

infile = sys.argv[1]
print(f"Opening: {infile}")
f = ROOT.TFile.Open(infile)
if not f or f.IsZombie():
    print(f"ERROR: cannot open {infile}")
    sys.exit(1)

tree4 = f.Get("tree4")
if not tree4:
    print("ERROR: tree4 not found in file")
    sys.exit(1)

GROUPS = {
    "proton"  : {"pdg": {2212, -2212}, "color": ROOT.kGreen+2,   "label": "Protons"},
    "neutron" : {"pdg": {2112, -2112}, "color": ROOT.kOrange+1,  "label": "Neutrons"},
    "pion"    : {"pdg": {211, -211, 111}, "color": ROOT.kBlue,   "label": "Pions (#pi^{#pm}, #pi^{0})"},
    "kaon"    : {"pdg": {321, -321, 130, 310, 311, -311}, "color": ROOT.kRed, "label": "Kaons"},
    "muon"    : {"pdg": {13, -13},     "color": ROOT.kMagenta+1, "label": "Muons (#mu^{#pm})"},
}

NBINS_KE,   KE_MIN,   KE_MAX   = 100, 0.0, 5000.0  # MeV
NBINS_EDEP, EDEP_MIN, EDEP_MAX = 100, 0.0,  500.0  # MeV

# Book histograms
for key, g in GROUPS.items():
    g["hKE"]   = ROOT.TH1D(f"hKE_{key}",
                            f"{g['label']};Kinetic Energy (MeV);Entries",
                            NBINS_KE, KE_MIN, KE_MAX)
    g["hEdep"] = ROOT.TH1D(f"hEdep_{key}",
                            f"{g['label']};Energy Deposit (MeV);Entries",
                            NBINS_EDEP, EDEP_MIN, EDEP_MAX)
    g["hKE"].SetLineColor(g["color"])
    g["hKE"].SetFillColorAlpha(g["color"], 0.25)
    g["hKE"].SetLineWidth(2)
    g["hEdep"].SetLineColor(g["color"])
    g["hEdep"].SetFillColorAlpha(g["color"], 0.25)
    g["hEdep"].SetLineWidth(2)
    g["count"] = 0

# Fill
for ev in tree4:
    pid  = ev.particle_id
    ke   = ev.hit_ke * 1000.0   # GeV -> MeV
    edep = ev.edep   * 1000.0
    for key, g in GROUPS.items():
        if pid in g["pdg"]:
            g["hKE"].Fill(ke)
            g["hEdep"].Fill(edep)
            g["count"] += 1
            break

# Summary
total = sum(g["count"] for g in GROUPS.values())
print(f"\n{'='*44}")
print(f"  Secondary hits  |  Source: {infile}")
print(f"{'='*44}")
for key, g in GROUPS.items():
    n = g["count"]
    frac = n / total * 100 if total > 0 else 0
    print(f"  {g['label']:<12}  {n:>8} hits  ({frac:.1f}%)")
print(f"  {'Total':<12}  {total:>8} hits")
print(f"{'='*44}\n")

# Draw one canvas per particle, one for KE and one for Edep
def save_plot(h, particle_label, xlabel, suffix, outname):
    c = ROOT.TCanvas(outname, outname, 900, 650)
    c.SetLogy()
    c.SetLeftMargin(0.13)
    c.SetRightMargin(0.06)
    c.SetBottomMargin(0.12)

    h.GetXaxis().SetTitle(xlabel)
    h.GetXaxis().SetTitleSize(0.048)
    h.GetYaxis().SetTitle("Entries")
    h.GetYaxis().SetTitleSize(0.048)

    if h.GetEntries() > 0:
        h.SetMinimum(0.5)
        h.Draw("HIST")
    else:
        h.Draw("HIST")   # draw empty frame so file is still produced

    tex = ROOT.TLatex()
    tex.SetNDC()
    tex.SetTextSize(0.042)
    tex.DrawLatex(0.13, 0.93, f"Secondary {particle_label} — {suffix}")

    c.SaveAs(f"{outname}.png")
    print(f"  Saved: {outname}.png  (entries: {int(h.GetEntries())})")

for key, g in GROUPS.items():
    save_plot(g["hKE"],   g["label"], "Kinetic Energy (MeV)", "KE Distribution",   f"{key}_KE")
    save_plot(g["hEdep"], g["label"], "Energy Deposit (MeV)", "Edep Distribution", f"{key}_Edep")

f.Close()
