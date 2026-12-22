"""Condition number of the eight candidate vectors (rows scaled to unit length) over the design range (Navid #24).
Full fixed layout, weights used for the modes. Output: results/candidate_conditioning.json"""
import glob, json, torch
import torch.nn.functional as F
g = torch.linspace(-1, 1, 21); B, Z = torch.meshgrid(g, g, indexing="ij"); x = torch.stack([B.flatten(), Z.flatten()], 1)
out = {}
for f in sorted(glob.glob("runs/experts/*L120.pt") + glob.glob("runs/experts/*L0.pt")):
    c = torch.load(f, map_location="cpu", weights_only=False); s = c.get("state_modes") or c["state"]
    b = c["state"]; get = lambda k: s[k] if k in s else b[k]
    h = (x - get("scale.m")) / get("scale.s")
    for i in (0, 2, 4, 6): h = F.silu(h @ get(f"body.{i}.weight").T + get(f"body.{i}.bias"))
    hh = h @ get("inH.weight").T + get("inH.bias"); e = get("codes") @ get("inE.weight").T; R = 8; cond = []
    for i in range(len(x)):
        z = F.silu(hh[i] + e); z = F.silu(z @ get("dec.1.weight").T + get("dec.1.bias"))
        o = (z @ get("dec.3.weight").T + get("dec.3.bias")).reshape(-1, R, get("dec.3.bias").numel() // R)
        Y = o.permute(1, 0, 2).reshape(R, -1)[:, get("gidx")].double(); Y = Y / Y.norm(dim=1, keepdim=True)
        ev = torch.linalg.eigvalsh(Y @ Y.T); cond.append(float((ev[-1] / ev[0].clamp(min=1e-300)).sqrt()))
    cond = torch.tensor(cond); n = f.split("/")[-1][:-3]
    out[n] = dict(median=float(cond.median()), max=float(cond.max())); print(n, {k: round(v, 1) for k, v in out[n].items()})
json.dump(out, open("results/candidate_conditioning.json", "w"), indent=1)
