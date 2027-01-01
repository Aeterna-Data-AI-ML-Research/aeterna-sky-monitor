# Aeterna Sky Monitor. From the repo root: bash scripts/run_discovery_browser.sh
# https://github.com/Aeterna-Data-AI-ML-Research/aeterna-sky-monitor
# Docs: web/discovery-browser/README.md  UI: http://127.0.0.1:8080
FROM python:3.13-slim-bookworm@sha256:f0fa218d5b06f9b9235024fa061cde2cb141f726de52134471053d2d9b5324a3
WORKDIR /app
COPY requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt
COPY browser.py app.py jobs.py results.py sources.py ./
COPY static ./static
ENV ROMAN_DISCOVERY_ROOT=/data/discovery \
    ROMAN_VERIFICATION_ROOT=/data/verification \
    ROMAN_DISCOVERIES_ROOT=/data/discoveries \
    ROMAN_SITE_ROOT=/data/site \
    ROMAN_OUTPUTS_ROOT=/data/outputs \
    PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1
EXPOSE 8080
HEALTHCHECK --interval=30s --timeout=5s --start-period=10s --retries=3 \
  CMD python -c "import urllib.request; urllib.request.urlopen('http://127.0.0.1:8080/api/health')"
CMD ["uvicorn", "app:app", "--host", "0.0.0.0", "--port", "8080"]
