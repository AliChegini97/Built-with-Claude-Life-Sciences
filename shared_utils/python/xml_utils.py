from bs4 import BeautifulSoup

def get_clean_text_from_xml(xml_path):
    """
    Parses a PubMed XML file and extracts the Abstract and Body sections.
    
    Args:
        xml_path (Path or str): Path to the .xml article file.
        
    Returns:
        tuple: (abstract_text, body_text)
    """
    with open(xml_path, 'r', encoding='utf-8') as f:
        soup = BeautifulSoup(f, 'xml') # Use XML parser
        
    # We mainly care about the abstract and the body. 
    # References and tables can often confuse the model in full-text processing.
    abstract_tag = soup.find('abstract')
    body_tag = soup.find('body')
    
    abstract_text = ""
    if abstract_tag:
        abstract_text = abstract_tag.get_text(separator=' ', strip=True)
        
    body_text = ""
    if body_tag:
        body_text = body_tag.get_text(separator=' ', strip=True)
        
    return abstract_text, body_text
