import httpx
import time
from tools import lookup_clinvar, pubmed_search

""" rsid = "rs334"

result = lookup_clinvar(rsid)
print(result) """

query = "CFTR p.Phe508del"
results = pubmed_search(query)