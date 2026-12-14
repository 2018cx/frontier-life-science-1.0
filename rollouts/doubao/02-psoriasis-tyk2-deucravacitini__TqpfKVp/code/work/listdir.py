import sys, urllib.request, re
url = sys.argv[1]
req = urllib.request.Request(url, headers={"User-Agent":"Mozilla/5.0"})
html = urllib.request.urlopen(req, timeout=60).read().decode()
for m in sorted(set(re.findall(r'href="([^"]+)"', html))):
    print(m)
