import sys
import re
import tiktoken
from pathlib import Path
from bs4 import BeautifulSoup

def estimate_tokens(text):
    """
    Estimate tokens using the tiktoken cl100k_base encoding.
    """
    try:
        encoding = tiktoken.get_encoding("cl100k_base")
        return len(encoding.encode(text))
    except Exception:
        # Fallback to rough estimate if tiktoken fails
        return len(text) // 4

def get_clean_text_from_xml(xml_path):
    """
    Experimental cleaner for XML article text.
    Target: Remove tables, figures, references, formulas, and other noise.
    Explicitly preserves Abstract and Results sections.
    """
    with open(xml_path, 'r', encoding='utf-8') as f:
        soup = BeautifulSoup(f, 'xml')
        
    # 1. Extract Abstract (before decomposition)
    abstract_tag = soup.find('abstract')
    abstract_text = abstract_tag.get_text(separator=' ', strip=True) if abstract_tag else ""
    
    # 2. Extract Results (before decomposition)
    results_tag = soup.find('sec', attrs={'sec-type': re.compile(r'^results$', re.I)})
    
    if not results_tag:
        for title_tag in soup.find_all('title'):
            title_text = title_tag.get_text().strip()
            if re.search(r'^(\d+\.?\s*)?results$', title_text, re.I):
                potential_sec = title_tag.find_parent('sec')
                if potential_sec:
                    results_tag = potential_sec
                    break
    
    results_text = results_tag.get_text(separator=' ', strip=True) if results_tag else ""

    # 3. Decompose noisy tags
    tags_to_decompose = [
        'table-wrap', 'fig', 'fig-group', 'supplementary-material', 
        'media', 'ack', 'ref-list', 'xref', 'notes', 'glossary',
        'chem-struct-wrap', 'inline-formula', 'disp-formula'
    ]
    
    for tag in soup.find_all(tags_to_decompose):
        tag.decompose()

    # 4. Extract Body (after noise removal)
    body_tag = soup.find('body')
    body_text = body_tag.get_text(separator=' ', strip=True) if body_tag else ""
    
    def post_process_text(text):
        text = re.sub(r'\[\s*[,.\s-]*\s*\]', '', text)
        text = re.sub(r'\(\s*[,.\s-]*\s*\)', '', text)
        text = re.sub(r'\s+', ' ', text)
        return text.strip()

    abstract_clean = post_process_text(abstract_text)
    results_clean = post_process_text(results_text)
    body_clean = post_process_text(body_text)
        
    return {
        'abstract': abstract_clean,
        'results': results_clean,
        'body': body_clean,
        'full_text': f"Abstract: {abstract_clean}\n\nResults Section: {results_clean}\n\nFull Body Text: {body_clean}".strip()
    }

def get_high_signal_text(xml_path, min_tokens=1000, max_tokens=15000):
    """
    Extracts and cleans only the Abstract and Results sections.
    Returns a dictionary with the combined text and a status flag.
    """
    res = get_clean_text_from_xml(xml_path)
    
    if not res['abstract'] or not res['results']:
        return {
            'text': "",
            'tokens': 0,
            'status': "Incomplete: Missing Abstract or Results"
        }
    
    combined_text = f"ABSTRACT:\n{res['abstract']}\n\nRESULTS:\n{res['results']}"
    token_count = estimate_tokens(combined_text)
    
    status = "Optimal"
    if token_count < min_tokens:
        status = "Flag: Extremely Short"
    elif token_count > max_tokens:
        status = "Flag: Extremely Long"
        
    return {
        'text': combined_text,
        'tokens': token_count,
        'status': status,
        'abstract': res['abstract'],
        'results': res['results']
    }
