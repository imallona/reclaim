"""MkDocs hook: fill the CLI page from the argparse help."""

from reclaim.cli import build_parser

PLACEHOLDER = '<!-- cli help -->'


def on_page_markdown(markdown, page, **kwargs):
    if PLACEHOLDER not in markdown:
        return markdown
    parser = build_parser()
    sections = ['```text\n' + parser.format_help() + '```']
    for name, sub in parser._subparsers._group_actions[0].choices.items():
        sections.append(f'## reclaim {name}\n\n```text\n{sub.format_help()}```')
    return markdown.replace(PLACEHOLDER, '\n\n'.join(sections))
