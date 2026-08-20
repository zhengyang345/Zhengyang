#!/usr/bin/env python3
# -*- coding: utf-8 -*-
import sys, os
sys.path.insert(0, os.path.join(os.getenv('COZE_WORKSPACE_PATH', '/workspace/projects'), 'src'))
from coze_coding_dev_sdk import DocumentGenerationClient

client = DocumentGenerationClient()

# Read markdown from file
with open('/workspace/projects/assets/bpa_tech_manual_content.md', 'r', encoding='utf-8') as f:
    markdown_content = f.read()

url = client.create_docx_from_markdown(markdown_content, "BPA_Technical_Framework_v4")
print(f"Download URL: {url}")
