import json, subprocess, time, sys
DOIS = {
 "marini2007":"10.1002/humu.20429","bodian2008":"10.1021/bi800026k","xiao2015":"10.1016/j.jsb.2015.05.002",
 "persikov2004":"10.1002/humu.20091","hulmes1973":"10.1016/0022-2836(73)90275-1","vaidyanathan2014a":"10.1109/TSP.2014.2331617",
 "vaidyanathan2014b":"10.1109/TSP.2014.2331624","vaidyanathan2020":"10.1098/rsta.2018.0446","mainardi2007":"10.1055/s-0038-1625380",
 "sweeney2008":"10.1074/jbc.M709319200","orgel2006":"10.1073/pnas.0502718103","richards2015":"10.1038/gim.2015.30",
 "gudmundsson2021":"10.1002/humu.24309","pagnamenta2025":"10.1101/2025.10.22.25338523","landrum2018":"10.1093/nar/gkx1153",
 "uniprot2025":"10.1093/nar/gkae1010","salacinska2021":"10.3389/fgene.2021.692978","dendunnen2016":"10.1002/humu.22981",
 "kyte1982":"10.1016/0022-2836(82)90515-0","zamyatnin1972":"10.1016/0079-6107(72)90005-3"}
out={}
for k,d in DOIS.items():
    r=subprocess.run(["curl","-s","-m","25",f"https://api.crossref.org/works/{d}"],capture_output=True,text=True)
    m=json.loads(r.stdout)["message"]
    out[k]={"doi":d,"authors":[(a.get("given",""),a.get("family",""),a.get("name","")) for a in m.get("author",[])],
            "title":m["title"][0],"journal":(m.get("container-title") or [""])[0],"volume":m.get("volume",""),
            "issue":m.get("issue",""),"page":m.get("page","") or m.get("article-number",""),
            "year_print":(m.get("published-print") or {}).get("date-parts",[[None]])[0][0],
            "year_online":(m.get("published-online") or {}).get("date-parts",[[None]])[0][0],
            "year_issued":m.get("issued",{}).get("date-parts",[[None]])[0][0],"type":m.get("type"),
            "institution":m.get("institution"),"publisher":m.get("publisher")}
    time.sleep(0.3)
json.dump(out,open("refs_crossref.json","w"),indent=1,ensure_ascii=False)
for k,v in out.items():
    print(k, v["year_print"], v["year_online"], v["year_issued"], "|", "; ".join((g+" "+f).strip() or n for g,f,n in v["authors"][:6]), "| n_auth",len(v["authors"]), "|", v["title"][:80], "|", v["journal"][:40], v["volume"], v["issue"], v["page"], v["type"])
