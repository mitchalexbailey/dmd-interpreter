#!/bin/bash
set -e

PROJECT_DIR="/home/mbrp5/projects/dmd-interpreter"
PORT=8002

cd "$PROJECT_DIR"

echo "Setting up virtual environment..."
python3 -m venv venv
source venv/bin/activate

echo "Installing requirements..."
pip install -r requirements.txt
pip install gunicorn

echo "Configuring systemd service..."
SERVICE_FILE="/etc/systemd/system/dmd-interpreter.service"
sudo bash -c "cat > $SERVICE_FILE" <<EOF
[Unit]
Description=Gunicorn instance to serve dmd-interpreter
After=network.target

[Service]
User=mbrp5
Group=www-data
WorkingDirectory=$PROJECT_DIR
Environment="PATH=$PROJECT_DIR/venv/bin"
ExecStart=$PROJECT_DIR/venv/bin/gunicorn --workers 3 --bind 127.0.0.1:$PORT app:app

[Install]
WantedBy=multi-user.target
EOF

echo "Reloading systemd and starting service..."
sudo systemctl daemon-reload
sudo systemctl enable dmd-interpreter
sudo systemctl restart dmd-interpreter

echo "Configuring nginx..."
sudo python3 -c '
import sys
conf = "/etc/nginx/sites-available/mitchalexbailey"
try:
    with open(conf, "r") as f:
        data = f.read()

    if "location /dmd-interpreter/" not in data:
        insertion = """
    # Project: dmd-interpreter (Port 8002)
    location /dmd-interpreter/ {
        proxy_pass http://127.0.0.1:8002/;
        proxy_set_header X-Forwarded-Prefix /dmd-interpreter;
        include proxy_params;
    }
"""
        data = data.replace("    location / {", insertion + "\n    location / {")
        with open(conf, "w") as f:
            f.write(data)
        print("Nginx configuration updated.")
    else:
        print("Nginx location block already exists.")
except Exception as e:
    print(f"Error updating Nginx: {e}")
    sys.exit(1)
'

echo "Restarting nginx..."
sudo systemctl restart nginx
echo "Deployment complete!"
