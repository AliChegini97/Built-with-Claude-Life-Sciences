import re
import json

def extract_info(client, text, model="qwen2.5:7b-instruct", max_tokens=100000, num_ctx=4096):
    """
    Queries the LLM to extract gene and mutation info from a provided text block.
    """
    system_prompt = (
        "Extract the main human mt-aaRS gene symbol and the specific protein mutations from the text.\n"
        "Return ONLY JSON: {\"gene\": \"...\", \"mutation\": \"...\"}"
    )
    
    try:
        response = client.chat.completions.create(
            model=model,
            messages=[
                {"role": "system", "content": system_prompt},
                {"role": "user", "content": f"Analyze this article deeply and extract the gene and mutations:\n\n{text}"}
            ],
            temperature=0.1,
            timeout=30.0 # Force a timeout if Ollama hangs
        )
        
        raw_output = response.choices[0].message.content.strip()
        
        # Strip thinking blocks if present
        cleaned_output = re.sub(r'<think>.*?</think>', '', raw_output, flags=re.DOTALL).strip()
        
        # Robust JSON extraction: Find the first { and last }
        json_match = re.search(r'(\{.*\})', cleaned_output, re.DOTALL)
        if json_match:
            cleaned_output = json_match.group(1)
        
        data = json.loads(cleaned_output)
        
        # Robust key extraction: handles both 'mutations' and 'mutation'
        mutations = data.get('mutations') or data.get('mutation', [])
        
        return {
            'gene': data.get('gene'),
            'mutations': mutations if isinstance(mutations, list) else [mutations],
            'raw_output': raw_output,
            'status': 'Success'
        }
    except json.JSONDecodeError:
        return {'gene': None, 'mutations': [], 'raw_output': raw_output, 'status': 'JSON Parse Error'}
    except Exception as e:
        return {'gene': None, 'mutations': [], 'raw_output': str(e), 'status': f'Error: {e}'}
